# Orthogonal Distance Regression based Bayesian Identification of Nonlinear Dynamics (ODR-BINDy)

[![DOI](https://zenodo.org/badge/1004831498.svg)](https://doi.org/10.5281/zenodo.16614237)

`ODR-BINDy` is a MATLAB package for automatic model discovery from low-dimensional time-series data.
Given full (but noisy) observations of the states, `ODR-BINDy` can automatically select the relevant terms from a given dictionary of nonlinear terms that presumably make up the model.
While it is heavily inspired by [SINDy](https://github.com/dynamicslab/pysindy), it is far more noise robust than most SINDy variants and is more akin to 4D-Var data assimilation.

### Learning Performance 
`ODR-BINDy` is shown to outperform the most cutting-edge and noise-robust SINDy variants. Below shows an example using Lorenz63. 

![success_rate_Lorenz](./docs/Lorenz_Success.svg)

We compared different SINDy variants in terms of success rate (rate of identifying the correct non-zero and zero terms in the library) over a range of noise levels and data length. `ODR-BINDy` is shown to be the most noise robust, surpassing [Ensemble-SINDy](https://github.com/urban-fasel/EnsembleSINDy), [modified-SINDy](https://github.com/dynamicslab/modified-SINDy) and [DySMHO](https://github.com/Baldea-Group/DySMHO).

### Speed
The typical run speed for learning a *3-dimensional system from a thousand of data points from a 2nd order dictionary* is around **2 minutes**. If you have a multi-core machine, this learning can be parallelised and sped up to **within a minute** (require MATLAB Parallel Toolbox). Call `ODR_BINDy_Greedy_Parallel` instead of `ODR_BINDy_Greedy` to use the parallelised version.

## Getting Started!
Run the Lorenz63 example `Lorenz.m` in MATLAB and start exploring! 

## Installation and dependency
This is a MATLAB package and should work out-of-the-box with `MATLAB R2024a+`. You should add all folders into your MATLAB path before running. The command `addpath(genpath('./'));` should add the path for you automatically when you call it at the top directory.

## Documentation
[This paper](https://arxiv.org/abs/2507.23426) introduce the theoretical background and some preliminary test on the performance of `ODR-BINDy`. You may also want to check out [our previous work](https://royalsocietypublishing.org/doi/full/10.1098/rspa.2024.0200), which detailed the advantage of selecting model by maximising Bayesian evidence.

We welcome more thorough documentation contribution from the community. Get in touch!

## Relevant packages
### Too slow ?!
If your data is too large to be handled by `ODR-BINDy` but not too noisy, why not try out the original `B-SINDy` in [llfung/B-SINDy](https://github.com/llfung/B-SINDy)? It is based on similar Bayesian model selection by evidence maximisation, but utilise a much faster linear-regression-based technique instead of full-fledged nonlinear optimisation.

### Do not have a MATLAB license?
We have also released [an app](https://github.com/llfung/ODR-BINDy-MATLABApp) for learning 2D and 3D dynamical systems. Follow the installation instructions, you can play with it without a MATLAB license!

## Roadmap
We are currently seeking funding and collaborator to expand this algorithm into a proper package in Python and JULIA, as well as providing documentation and integrating proper CI/CD workflow. Get in touch if you're interested! 

## Note on dependency and license
Some utility code (namely, `SparseGalerkin.m`, `poolData.m`, `poolDataList.m`) for visualisation is reproduced from [SINDy](https://doi.org/10.1073/pnas.1517384113) by Brunton, Proctor & Kutz (2016, PNAS) with permission. 

