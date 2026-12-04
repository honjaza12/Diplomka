# Recoil-Jet $p_{\mathrm{T}}$ Spectrum Unfolding (ALICE / CERN)

Statistical data analysis and signal reconstruction pipeline developed in **C++** using **CERN ROOT** and **RooUnfold** as part of my Master's thesis in Nuclear and Particle Physics at CTU in Prague (FNSPE).

## Overview
Experimental measurements of particle jets are distorted by finite detector resolution and background fluctuations. This repository implements regularized matrix inversion (unfolding) algorithms to reconstruct true transverse momentum ($p_{\mathrm{T}}$) distributions from raw experimental data and quantify systematic uncertainties.

## Key Features & Methodology
* **Inverse Problem Solving:** Implementation of Iterative Bayesian (D'Agostini) and Singular Value Decomposition (SVD) unfolding methods via `RooUnfold`.
* **Response Matrix Construction:** Modeling detector response and mapping between true and measured distributions.
* **Statistical Validation:** Closure tests, regularization parameter optimization, and bias-variance trade-off analysis.
* **Uncertainty Quantification:** Propagation of statistical errors and estimation of systematic uncertainty envelopes across model variations.

## Tech Stack
* **Language:** C++ (STL, Object-Oriented Programming)
* **Frameworks & Libraries:** CERN ROOT (v6.32+), RooUnfold
* **Environment:** Linux (Ubuntu), Git

## Repository Structure
* **`Recoil_jet_shifted.c`** – Calculation of raw recoil jet yields ($\Delta_{\mathrm{recoil}}$) and background fluctuation ($\delta p_{\mathrm{T}}$) distributions across centrality classes.
* **`RM.cpp`** – Construction and normalization of detector and background response matrices.
* **`unfolding.cpp`** – Iterative Bayesian and SVD unfolding using `RooUnfold`, closure/refolding validation tests, $I_{\mathrm{AA}}$ centrality ratio calculation, and systematic uncertainty evaluation (iterations, unfolding method, prior shape, and binning variations).

