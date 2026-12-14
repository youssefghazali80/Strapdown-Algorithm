# Strapdown Inertial Navigation System (SINS)

Python implementation of a strapdown inertial-navigation exercise using IMU measurements to estimate attitude, velocity and position in a local North-East-Down (NED) frame. GNSS positions and reference roll, pitch and yaw from the iMAR dataset provide comparison trajectories.

## Example result

![Original comparison of the strapdown and reference trajectories](trajectory.png)

The figure is the existing project result, not a newly reproduced benchmark.

## Method

1. **Initialization:** Estimate the mean longitude, latitude, height, initial attitude and local gravity magnitude during a selected stationary interval. Set the initial velocity to zero.
2. **Attitude update:** Integrate gyroscope measurements and compensate for the Earth's rotation and the navigation-frame transport rate.
3. **Velocity update:** Rotate specific force into NED, apply empirical gravity and Coriolis/transport terms.
4. **Position update:** Integrate velocity to estimate geodetic coordinates on the GRS80 reference ellipsoid.
5. **Evaluation:** Convert the estimated longitude and latitude to UTM coordinates and compare the estimated trajectory and attitude against the available reference data.

The code uses a first-order attitude matrix update and numerical integration. The initialization also calculates a median gyro-bias estimate; it is not applied in the current integration loop.

### Mathematical overview

The continuous-time NED mechanization equations motivating the implementation are:

$$\dot{C}_b^n = C_b^n \Omega_{ib}^b - (\Omega_{ie}^n + \Omega_{en}^n) C_b^n$$

$$\dot{v}_{eb}^n = C_b^n f^b - (2\Omega_{ie}^n + \Omega_{en}^n) v_{eb}^n + g^n$$

$$\dot{L} = \frac{v_N}{R_N + h}, \quad \dot{\lambda} = \frac{v_E}{(R_E + h)\cos L}, \quad \dot{h} = -v_D$$

The notebook's stored positions use the order longitude, latitude, altitude, with angles in radians. Velocity is in North-East-Down order.

## Repository layout

| Path | Description |
| --- | --- |
| [JupyterNotebook/Ex02.ipynb](JupyterNotebook/Ex02.ipynb) | Data reading, initialization, integration loop and visualization. |
| [JupyterNotebook/functions.py](JupyterNotebook/functions.py) | Navigation update equations, coordinate transformations and plotting. |
| [JupyterNotebook/src/imardata.py](JupyterNotebook/src/imardata.py) | iMAR dataset loader and visualization helpers. |
| `JupyterNotebook/data/IMAR_2018.mat` | Bundled IMU, GNSS and reference attitude dataset (approximately 35 MB). |
| [Ex2_Introduction.pdf](Ex2_Introduction.pdf), [Ex2_supplementary.pdf](Ex2_supplementary.pdf) | Original exercise material. |
| [tests/](tests/) | Numerical checks for rotation, position and UTM conversion. |

## Run the notebook

~~~bash
git clone https://github.com/youssefghazali80/Strapdown-Algorithm.git
cd Strapdown-Algorithm
python -m venv .venv
# macOS/Linux:
source .venv/bin/activate
# Windows PowerShell (instead of source):
# .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
cd JupyterNotebook
jupyter lab Ex02.ipynb
~~~

Select the virtual environment's Python kernel and run the notebook cells in order. Launch Jupyter from `JupyterNotebook/` because the notebook uses relative dataset and module paths. The original notebook contains saved Plotly visualizations and can take time to render. It uses a selected interval of the reference dataset; do not assume the entire flight has been processed.

From the repository root, run `python -m unittest discover -s tests -v`.

## Limitations

This is an educational inertial-navigation implementation, not a validated or certified navigation system. The current algorithm runs without GNSS measurement fusion during integration; sensor bias, integration drift, numerical stability and positioning accuracy require further study. The dataset and supplied exercise materials are retained with their original attribution.
