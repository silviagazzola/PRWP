======================================================================
		PROXIMAL RESIDUAL WHITENESS PRINCIPLE (PRWP)
======================================================================

1. OVERVIEW
-----------
This repository contains the some of the codes associated with the paper:

    Ali Gholami, Silvia Gazzola and Toktam Zand
    "Adaptive and Efficient Residual Whiteness Principle 
     via Alternating Direction Method of Multipliers 
     and Proximal Mappings"
    SIAM J. IMAGING SCIENCES, 2026 

The codes implement the proximal operator for the L_2^2/L_1^2 functional,
together with a 1D deconvolution test problem.

2. REQUIREMENTS
---------------
Programming language and version: MATLAB R2024a or later

3. REPOSITORY STRUCTURE
-----------------------
The following is an illustrative directory structure; adapt as needed.

    readme.txt       			This file.
    Aux/             			Auxiliary files.
    prox_L2L1ratio.m 		     	Function computing the proximal operator
	      		     	     	for the L_2^2/L_1^2 functional
    test_reg_parameter_decon_TV_IRLS.m  Script for  1D TV deconvolution through IRLS 
					and PRWP
    test_reg_parameter_decon_TV_ADMM.m	Script for  1D TV deconvolution through ADMM 
					and PRWP
