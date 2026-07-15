# Satellite Attitude Control using Sliding Mode Control (SMC)

This repository contains a MATLAB implementation and theoretical documentation for the design of a Sliding Mode Controller (SMC) to stabilize the attitude of a rigid-body satellite.

## Project Overview
The objective is to design a robust attitude control law that handles:
- Nonlinear rigid body dynamics (Euler's equations).
- External environmental disturbances (constant and sinusoidal).
- Attitude representation using quaternions (to avoid singularity).

## Mathematical Formulation

### 1. Dynamics
The satellite rigid body dynamics are governed by:

$$J \dot{\omega} = -\omega^ \times J \omega + u + \tau_{dist}$$

### 2. Control Strategy
We define the attitude error quaternion as $q_e = q_d^{-1} \otimes q$. The sliding surface is chosen as:

$$s = \omega + \lambda q_{ev}$$

where \lambda is a positive definite diagonal matrix.

### 3. Control Law
To mitigate chattering, a saturation function (sat) is used instead of the signum function:

$$u = \omega^\times J \omega - J \lambda \dot{q}_{ev} - K s - \rho \mathrm{sat}(s)$$

## Files Included
- `mfile_smc.m`: The main MATLAB simulation script. It includes:
  - Inertia matrix definition.
  - Quaternion-based kinematics integration.
  - Sliding Mode Control logic (with `sat` implementation).
  - Disturbance modeling.
  - Visualization of phase plots and control effort.
- `sec1.tex`: The theoretical report (in Persian) detailing the stability analysis via Lyapunov candidate function $V = 1/2 s^T J s$.

## Requirements
- MATLAB (tested with standard toolboxes).

## Usage
1. Open `mfile_smc.m` in MATLAB.
2. Adjust the parameters ($K, \lambda, \rho$) if necessary.
3. Run the script to generate the attitude plots and control effort analysis.

## Simulation Results

### Phase plane with saturation
![Phase plane with saturation](Figures/SMC_phasePlane_sat.png)

### Phase plane with sign function
![Phase plane with sign function](Figures/SMC_phasePlane_sign.png)

### Time-response results with saturation
![Time-response results with saturation](Figures/SMC_results_sat.png)

### Time-response results with sign function
![Time-response results with sign function](Figures/SMC_results_sign.png)

---
Created for Control Systems Engineering.
