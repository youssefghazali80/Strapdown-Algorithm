# Strapdown Inertial Navigation System (SINS) Implementation

![Python](https://img.shields.io/badge/Python-3.8%2B-blue)
![NumPy](https://img.shields.io/badge/NumPy-1.21%2B-blue)
![Status](https://img.shields.io/badge/Status-Completed-success)

A 6-DOF Strapdown Inertial Navigation System (SINS) implemented in Python. This project processes high-frequency raw IMU data (accelerometer and gyroscope) to estimate the position, velocity, and attitude of a moving platform in the North-East-Down (NED) local navigation frame.

## 🚀 Project Overview

The goal of this project is to implement the mechanization equations required to convert raw specific force and angular rates into a navigation solution without the aid of a gimballed platform (hence "strapdown").

Key features include:
* **Initialization:** Static alignment to estimate initial roll, pitch, and accelerometer/gyroscope biases.
* **Attitude Update:** Integration of angular rates using rotation matrices ($C_b^n$) to track orientation.
* **Velocity Update:** Transformation of specific force to the navigation frame, correcting for **Coriolis effect**, **Transport rate**, and **Earth rotation rate**.
* **Position Update:** Integration of velocity to update Geodetic coordinates (Latitude, Longitude, Height) on the GRS80 ellipsoid.
* **Gravity Modeling:** Implementation of local gravity vector compensation to isolate motion acceleration from gravity.

## 🛠️ Tech Stack & Dependencies

* **Python 3.x**
* **NumPy:** For high-performance matrix operations and linear algebra.
* **SciPy:** For interpolation and signal processing.
* **Plotly:** For interactive 3D visualization of the flight trajectory.

## 🧮 Mathematical Framework

This implementation follows the standard SINS mechanization equations for the NED frame.

### 1. Rotation Update
The rotation matrix is updated using the skew-symmetric form of the angular rate vector, correcting for Earth's rotation ($\Omega_{ie}^n$) and the transport rate ($\Omega_{en}^n$):

$$\dot{C}_b^n = C_b^n \Omega_{ib}^b - (\Omega_{ie}^n + \Omega_{en}^n) C_b^n$$

### 2. Velocity Update
Specific force ($f^b$) is transformed to the navigation frame and integrated, accounting for the Coriolis effect and local gravity ($g^n$):

$$\dot{v}_{eb}^n = C_b^n f^b - (2\Omega_{ie}^n + \Omega_{en}^n) v_{eb}^n + g^n$$

### 3. Position Update
Geodetic coordinates are updated based on the curvature radii of the Earth ellipsoid ($R_N$ and $R_E$):

$$\dot{L} = \frac{v_N}{R_N + h}, \quad \dot{\lambda} = \frac{v_E}{(R_E + h)\cos L}, \quad \dot{h} = -v_D$$

## 📂 Project Structure
```text
├── data/
│   └── IMAR_2018.mat      # Raw flight data (IMU + Reference GPS)
├── src/
│   ├── imardata.py 
│   └──__pycache__
├── jupyternotebook/
    ├── main.ipynb          # Jupyter Notebook for execution and visualization
    └──functions.py         # Core navigation algorithms (SINS logic)
├── images/                 # screenshot for both the trajectory from GPS and the Strapdown algorithm.
└── README.md               # Project documentation
