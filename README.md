# Pairwise-Estimation-for-the-Drift-Diffusion-Model

## Overview

This repository contains the code for [Wu, Gao, Voss, and Tuerlinckx (2026), "Divide-and-conquer: towards generalizable amortized Bayesian inference for the drift diffusion model", arXiv:2608.03566](https://arxiv.org/abs/2608.03566). Amortized Bayesian inference (ABI) can fit the drift diffusion model (DDM) almost instantly, but a neural network trained for one experimental design cannot be applied to another. We address this by splitting the data into **pairs of conditions**. Every pair has the same structure, so a single network trained on two-condition data can be reused for designs with more conditions, without retraining. The posteriors from all pairs are then combined with consensus MCMC and calibrated with importance sampling to approximate the full posterior. The same strategy also works with MCMC, which we use as a benchmark.

## Studies in the paper

| Study | Model | Design | Estimation |
|---|---|---|---|
| Setting 1 | Standard DDM | 4 conditions; drift rate varies | ABI, MCMC |
| Setting 2 | Standard DDM | 3 × 2 (stimulus × instruction); drift rate and boundary separation vary | ABI, MCMC |
| Setting 3 | DDM with inter-trial variability | 3 conditions; drift rate varies | ABI |
| Real data (Ratcliff & Rouder, 1998) | Standard DDM | 33 × 2 (brightness × speed/accuracy instruction); drift rate and boundary separation vary | ABI, MCMC |
