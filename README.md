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
J * \dot{\omega} = -\omega^	imes J \omega + u + 	au_{dist}

### 2. Control Strategy
We define the attitude error quaternion as q_e = q_d^{-1} \otimes q. The sliding surface is chosen as:
s = \omega + \lambda q_{ev}
where \lambda is a positive definite diagonal matrix.

### 3. Control Law
To mitigate chattering, a saturation function (sat) is used instead of the signum function:
u = \omega^	imes J \omega - J \lambda \dot{q}_{ev} - K s - 
ho \operatorname{sat}(s)

## Files Included
- `mfile_smc.m`: The main MATLAB simulation script. It includes:
  - Inertia matrix definition.
  - Quaternion-based kinematics integration.
  - Sliding Mode Control logic (with `sat` implementation).
  - Disturbance modeling.
  - Visualization of phase plots and control effort.
- `sec1.tex`: The theoretical report (in Persian) detailing the stability analysis via Lyapunov candidate function V = 1/2 s^T J s.

## Requirements
- MATLAB (tested with standard toolboxes).

## Usage
1. Open `mfile_smc.m` in MATLAB.
2. Adjust the parameters (K, \lambda, 
ho) if necessary.
3. Run the script to generate the attitude plots and control effort analysis.

---
Created for Control Systems Engineering.
