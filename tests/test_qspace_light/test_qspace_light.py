"""Regression tests for the opt-in qspace_light Ensemble mode.

Covers:
- standard 3D light mode does not retain (3N,3N) supercell pols and forbids the
  real-space update_weights (clear error instead of silent misbehavior);
- default mode is unchanged (eager pols, real-space update works);
- light update_weights_fourier reproduces the default fourier rho BITWISE,
  also when the new dyn reorders the sorted supercell modes (the ASR mode
  maps must be refreshed together with the dyn they describe);
- the Gamma-block ASR mask equals Structure.get_asr_modes ground truth;
- 1D systems (one_dim_axis set) take the legacy rotational ASR branch in
  light mode too (fallback with transient full pols);
- the fourier sscha_energies (init / init_from_structures) match the
  real-space formula in value, sign and units;
- after a real-space update_weights the Fourier caches describe the current
  (possibly relaxed) centroids, and refresh_qspace_caches has no side effects
  on the real-space state;
- get_fourier_forces refuses a q grid where Gamma is not the first point.
"""
import os
import pytest
import numpy as np
import cellconstructor as CC
import cellconstructor.Phonons
import sscha, sscha.Ensemble

# The light mode is built on DiagonalizeSupercell(q_only=True), which only
# newer CellConstructor releases provide. Skip the whole module rather than
# fail when it is missing: nothing here can run, and the failure would say
# nothing about this package.
if not bool(getattr(sscha.Ensemble, "_CC_HAS_Q_ONLY", False)):
    pytest.skip(
        "the installed CellConstructor has no "
        "DiagonalizeSupercell(q_only=True), which qspace_light requires",
        allow_module_level=True)

_JULIA = bool(getattr(sscha.Ensemble, "__JULIA_EXT__", False))
needs_julia = pytest.mark.skipif(
    not _JULIA, reason="Julia Fourier backend not available")


def _get_dyn(supercell=(3, 3, 3)):
    """Small 2-atom EMT crystal with a real q grid (deterministic)."""
    import ase.calculators.emt
    np.random.seed(0)
    struct = CC.Structure.Structure(2)
    a_param = 4.0
    struct.unit_cell = np.eye(3) * a_param
    struct.atoms[0] = "Au"
    struct.atoms[1] = "Ag"
    struct.coords[1, :] = np.ones(3) * a_param / 2 + 0.2
    struct.build_masses()
    calc = ase.calculators.emt.EMT()
    dyn = CC.Phonons.compute_phonons_finite_displacements(
        struct, calc, supercell=supercell)
    dyn.AdjustQStar()
    dyn.Symmetrize()
    dyn.ForcePositiveDefinite()
    return dyn


def _reordered_dyn(dyn, factor=25.0):
    """Copy of dyn with one non-Gamma q block scaled: same ASR, but the
    global sorted order of the supercell modes interleaves differently."""
    new_dyn = dyn.Copy()
    iq = int(np.argmax([np.linalg.norm(q) for q in dyn.q_tot]))
    assert np.linalg.norm(dyn.q_tot[iq]) > 1e-8
    new_dyn.dynmats[iq][:, :] *= factor
    return new_dyn


def test_light_no_pols_and_rs_update_raises():
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(1)
    ens = sscha.Ensemble.Ensemble(dyn, T, qspace_light=True)
    ens.generate(4)
    assert ens.pols_0 is None
    assert ens.current_pols is None
    with pytest.raises(RuntimeError):
        ens.update_weights(dyn.Copy(), T)
    # still no (3N,3N) after the failed call
    assert ens.pols_0 is None
    assert ens.current_pols is None


def test_default_mode_unchanged():
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(1)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)
    nat_sc = dyn.structure.N_atoms * int(np.prod(dyn.GetSupercell()))
    assert ens.pols_0 is not None and ens.pols_0.shape == (3 * nat_sc, 3 * nat_sc)
    assert ens.current_pols is not None
    ens.update_weights(_reordered_dyn(dyn, 1.1), T)
    ens.update_weights(_reordered_dyn(dyn, 1.05), T)
    assert np.all(np.isfinite(ens.rho))


@needs_julia
def test_light_ft_rho_bitwise_vs_default_ft():
    dyn = _get_dyn()
    T = 300.0
    new_dyn = _reordered_dyn(dyn, 25.0)  # reorders the sorted supercell modes

    np.random.seed(2)
    ens_d = sscha.Ensemble.Ensemble(dyn, T)
    ens_d.generate(8)
    np.random.seed(2)
    ens_l = sscha.Ensemble.Ensemble(dyn, T, qspace_light=True)
    ens_l.generate(8)

    ens_d.update_weights_fourier(new_dyn, T)
    ens_l.update_weights_fourier(new_dyn, T)

    assert np.array_equal(ens_l.rho, ens_d.rho), \
        "light fourier rho differs from the default fourier rho"
    assert ens_l.pols_0 is None and ens_l.current_pols is None


@needs_julia
def test_light_asr_mask_matches_get_asr_modes():
    dyn = _get_dyn()
    T = 300.0
    new_dyn = _reordered_dyn(dyn, 25.0)

    np.random.seed(3)
    ens = sscha.Ensemble.Ensemble(dyn, T, qspace_light=True)
    ens.generate(4)
    ens.update_weights_fourier(new_dyn, T)

    # The stored maps must be coherent with current_dyn (freshly recomputed)
    _, iq_ref, band_ref, _, _ = ens.current_dyn.DiagonalizeSupercell(q_only=True)
    assert np.array_equal(ens.mode_iq_current, iq_ref)
    assert np.array_equal(ens.mode_band_current, band_ref)

    # Gamma-block ASR mask == full get_asr_modes ground truth
    mask_light = ens._get_asr_modes_gamma(
        ens.pols_q_current, ens.mode_iq_current, ens.mode_band_current,
        ens.current_dyn)
    full_pols = ens.current_dyn.DiagonalizeSupercell(return_qmodes=True)[1]
    super_struct = ens.current_dyn.structure.generate_supercell(
        ens.current_dyn.GetSupercell())
    mask_truth = super_struct.get_asr_modes(full_pols)
    assert np.array_equal(mask_light, mask_truth)


@needs_julia
def test_light_1d_rotational_asr_fallback():
    total_path = os.path.dirname(os.path.abspath(__file__))
    dyn = CC.Phonons.Phonons(os.path.join(total_path, "..", "test_1d_mat",
                                          "1ddyn_asr"))
    dyn.structure.one_dim_axis = 2
    dyn.Symmetrize()
    dyn.ForcePositiveDefinite()

    # Sanity: the 1D system has 4 ASR modes (3 translations + 1 rotation)
    w, p = dyn.DiagonalizeSupercell()
    assert np.sum(dyn.structure.get_asr_modes(p).astype(int)) == 4

    T = 100.0
    new_dyn = dyn.Copy()
    for i in range(len(new_dyn.dynmats)):
        new_dyn.dynmats[i][:, :] *= 1.1

    np.random.seed(4)
    ens_d = sscha.Ensemble.Ensemble(dyn, T)
    ens_d.generate(8)
    np.random.seed(4)
    ens_l = sscha.Ensemble.Ensemble(dyn, T, qspace_light=True)
    ens_l.generate(8)

    ens_d.update_weights(new_dyn, T)          # legacy real-space reference
    ens_l.update_weights_fourier(new_dyn, T)  # light fourier with 1D fallback

    # Without the one_dim_axis fallback the light path would keep the
    # rotational mode in the reweighting (translations-only mask) and rho
    # would be wildly different; with it, only cross-path fp noise remains.
    assert np.allclose(ens_l.rho, ens_d.rho, rtol=1e-6), \
        "1D light fourier rho does not match the real-space reference"


@needs_julia
def test_generate_fourier_sscha_energies_and_forces():
    """After generate(), the fourier-side sscha_energies must equal the
    real-space SSCHA formula (they used to have the wrong sign) and
    sscha_forces_qspace must be stored in Ry/A (a conversion was missing)."""
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(5)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)

    e_ref, f_ref = ens.dyn_0.get_energy_forces(None, displacement=ens.u_disps)
    assert np.allclose(ens.sscha_energies, e_ref, rtol=1e-8, atol=1e-12)

    f_back = sscha.Ensemble.julia.Main.vector_q2r(
        ens.sscha_forces_qspace, ens.q_grid, ens.itau, ens.r_lat)
    assert np.allclose(f_back.reshape(f_ref.shape), f_ref,
                       rtol=1e-6, atol=1e-10)


@needs_julia
def test_init_fourier_sscha_energies_match_realspace():
    """Ensemble.init() on the fourier path must compute sscha_energies from
    the SSCHA forces (it used to use the ab-initio forces_qspace)."""
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(6)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)
    ens.fourier_gradient = True
    ens.init()

    e_ref, f_ref = ens.dyn_0.get_energy_forces(None, displacement=ens.u_disps)
    assert np.allclose(ens.sscha_energies, e_ref, rtol=1e-8, atol=1e-12)
    assert np.allclose(ens.sscha_forces, f_ref, rtol=1e-6, atol=1e-10)


@needs_julia
def test_qspace_caches_coherent_after_realspace_update_relaxed_structure():
    """After a real-space update_weights with moved centroids, the Fourier
    caches must describe the displacements w.r.t. the NEW centroids and the
    SSCHA forces of the new dyn (they used to keep describing dyn_0), while
    refresh_qspace_caches leaves rho, sscha_energies and the real-space state
    untouched."""
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(7)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(6)

    # Scale every block: _reordered_dyn scales q but not -q, which no real
    # supercell force constant can represent, so its real-space and q-space
    # harmonic forces legitimately differ.
    new_dyn = dyn.Copy()
    for iq in range(len(new_dyn.dynmats)):
        new_dyn.dynmats[iq] = new_dyn.dynmats[iq] * 1.2
    new_dyn.structure.coords[1, :] += 0.03  # relaxed centroid
    ens.update_weights(new_dyn, T)

    def check_coherent():
        u_back = sscha.Ensemble.julia.Main.vector_q2r(
            ens.u_disps_qspace, ens.q_grid, ens.itau, ens.r_lat)
        assert np.allclose(u_back, ens.u_disps, atol=1e-10)
        # ...and NOT the dyn_0-referenced ones
        assert not np.allclose(u_back, ens.u_disps_original, atol=1e-6)
        f_back = sscha.Ensemble.julia.Main.vector_q2r(
            ens.sscha_forces_qspace, ens.q_grid, ens.itau, ens.r_lat)
        assert np.allclose(f_back.reshape(ens.sscha_forces.shape),
                           ens.sscha_forces, atol=1e-10)
        u0_back = sscha.Ensemble.julia.Main.vector_q2r(
            ens.u_disps_original_qspace, ens.q_grid, ens.itau, ens.r_lat)
        assert np.allclose(u0_back, ens.u_disps_original, atol=1e-10)

    check_coherent()

    before = {
        "rho": ens.rho.copy(),
        "sscha_energies": ens.sscha_energies.copy(),
        "sscha_forces": ens.sscha_forces.copy(),
        "u_disps": ens.u_disps.copy(),
        "u_disps_original": ens.u_disps_original.copy(),
        "forces_qspace": ens.forces_qspace.copy(),
        "u_disps_original_qspace": ens.u_disps_original_qspace.copy(),
    }
    # Stale the caches by hand, then refresh them
    ens.u_disps_qspace[:] = ens.u_disps_original_qspace
    ens.sscha_forces_qspace[:] = 0
    ens.refresh_qspace_caches()
    for key, val in before.items():
        assert np.array_equal(getattr(ens, key), val), \
            "refresh modified ensemble.%s" % key
    check_coherent()


@needs_julia
def test_refresh_qspace_caches_rejects_other_q_grid():
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(8)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)
    reordered = dyn.Copy()
    reordered.q_tot = reordered.q_tot[::-1]
    reordered.dynmats = reordered.dynmats[::-1]
    ens.current_dyn = reordered
    with pytest.raises(ValueError):
        ens.refresh_qspace_caches()


@needs_julia
def test_get_fourier_forces_requires_gamma_first():
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(9)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)
    ens.get_fourier_forces(get_error=False)  # Gamma first: fine
    ens.q_grid = np.roll(ens.q_grid, 1, axis=0)
    with pytest.raises(ValueError):
        ens.get_fourier_forces(get_error=False)


@needs_julia
def test_fourier_update_rejects_reordered_q_and_changed_cell():
    """update_weights_fourier contracts dynq with u_disps_qspace index by
    index: a dyn with permuted q_tot or a different unit cell must be
    rejected loudly instead of silently mixing q points."""
    dyn = _get_dyn()
    T = 300.0
    np.random.seed(10)
    ens = sscha.Ensemble.Ensemble(dyn, T)
    ens.generate(4)

    # Permuted q ordering (swap two non-Gamma points)
    perm_dyn = dyn.Copy()
    perm_dyn.q_tot[1], perm_dyn.q_tot[2] = \
        perm_dyn.q_tot[2].copy(), perm_dyn.q_tot[1].copy()
    perm_dyn.dynmats[1], perm_dyn.dynmats[2] = \
        perm_dyn.dynmats[2].copy(), perm_dyn.dynmats[1].copy()
    with pytest.raises(ValueError):
        ens.update_weights_fourier(perm_dyn, T)

    # Changed unit cell (uniform 1% strain)
    cell_dyn = dyn.Copy()
    cell_dyn.structure.unit_cell = cell_dyn.structure.unit_cell * 1.01
    with pytest.raises(ValueError):
        ens.update_weights_fourier(cell_dyn, T)

    # A tiny strain must be rejected too: the guard uses rtol=0, so the
    # stated atol=1e-8 is the actual tolerance (np.allclose's default
    # rtol=1e-5 would silently let ~1e-5 relative strains through)
    tiny_dyn = dyn.Copy()
    tiny_dyn.structure.unit_cell = tiny_dyn.structure.unit_cell * (1 + 3e-6)
    with pytest.raises(ValueError):
        ens.update_weights_fourier(tiny_dyn, T)

    # The unmodified dyn still works after the failed attempts
    ens.update_weights_fourier(_reordered_dyn(dyn, 1.1), T)
    assert np.all(np.isfinite(ens.rho))


@needs_julia
def test_reference_quadratic_on_complex_q_pairs(tmp_path):
    """Each u(q) is complex; a conjugate transpose in Y*u is not a transpose."""
    dyn = _get_dyn((3, 3, 3))
    ens = sscha.Ensemble.Ensemble(dyn, 300.0)
    ens.generate(8)
    ens.save_bin(str(tmp_path))
    target = dyn.Copy()
    target.structure.coords[-1, 0] += 0.01
    for matrix in target.dynmats:
        matrix *= 1.03
    main = sscha.Ensemble.julia.Main
    u = ens.u_disps_original_qspace
    Y = main.get_upsilon_fourier(ens.w_q_0, ens.pols_q_0,
                                 dyn.structure.get_masses_array(), ens.T0)
    # q_opposite_index is 1-based for the Julia kernels.
    pairs = np.asarray(ens.q_opposite_index) != np.arange(1, 28)
    assert pairs.sum() == 26
    assert np.abs(u[:, :, pairs].imag).max() > 1e-6
    assert np.abs(Y[:, :, pairs].imag).max() > 1e-6
    expected = np.einsum("nkq,khq,nhq->n", u.conj(), Y, u).real
    np.testing.assert_allclose(main.quadratic_form_fourier(Y, u), expected,
                               rtol=2e-13, atol=1e-12)

    # Constant reference, then different data with the *same* shape, then a
    # changed sampling temperature. Compare warm vs fresh, uncached evaluation.
    for change in ("original", "repeat", "coordinates", "temperature",
                   "regenerate", "reload", "subset"):
        if change == "coordinates":
            u[0] *= 1.1  # in-place, preserving conjugate partners
        elif change == "temperature":
            ens.T0 += 10.0
        elif change == "regenerate":
            ens.generate(8)
        elif change == "reload":
            ens.load_bin(str(tmp_path), avoid_loading_dyn=True)
        elif change == "subset":
            ens = ens.split(np.arange(ens.N) % 2 == 0)
        ens.update_weights_fourier(target, 310.0)
        warm = ens.rho.copy()
        ens.__dict__.pop("_reference_uYu")
        ens.update_weights_fourier(target, 310.0)
        np.testing.assert_array_equal(ens.rho, warm)
