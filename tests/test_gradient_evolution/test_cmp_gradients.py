# -*- coding: utf-8 -*-
from __future__ import print_function
from __future__ import division

import sys, os
import numpy as np
import cellconstructor as CC
import cellconstructor.Phonons

import sscha, sscha.Ensemble
import sscha.SchaMinimizer

"""
This test makes a simple relaxation of the sample ensemble
provided within this distribution
"""

def test_gradient_comparison(input_dir, verbose = False):
    DATA_PATH = os.path.join(input_dir, "../../Examples/ensemble_data_test/")

    dyn_start = CC.Phonons.Phonons(os.path.join(DATA_PATH, "dyn"))


    # Perform the minimization
    ens = sscha.Ensemble.Ensemble(dyn_start, 0, dyn_start.GetSupercell())
    ens.load(DATA_PATH, 2, 1000)

    minim = sscha.SchaMinimizer.SSCHA_Minimizer(ens)
    minim.minim_struct = True
    minim.min_step_dyn = 0.5
    minim.min_step_struc = 0.5
    minim.meaningful_factor = 1e-10
    minim.max_ka = 5

    class CG:
        def __init__(self):
            self.ka = 0
        def compare_gradients(self, dyn_grad, struct_grad):
            ka = self.ka
            
            reference = os.path.join(input_dir, "grad_{}.dat".format(ka))
            if not os.path.exists(reference):
                np.savetxt("grad_{}.dat".format(ka), np.real(dyn_grad[0,:,:]))
            else:
                correct_grad = np.loadtxt(reference)
                diff = np.max(np.abs(dyn_grad - correct_grad))
                print("KA = {} | difference = {}".format(ka, diff))
            self.ka += 1

    cg = CG()
    
    minim.init()
    minim.run(custom_function_gradient = cg.compare_gradients)
    minim.finalize()

    

if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    test_gradient_comparison(os.getcwd(), True)
