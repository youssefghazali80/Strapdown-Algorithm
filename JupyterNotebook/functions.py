import numpy as np
from scipy import interpolate
import plotly.graph_objects as go

def initialization(imardata, time_init):

    idximu = np.where((imardata.imutime>time_init[0]) & (imardata.imutime<time_init[1]))[0]
    idxgps = np.where((imardata.gpstime>time_init[0]) & (imardata.gpstime<time_init[1]))[0]
    if idximu.size == 0 or idxgps.size == 0:
        raise ValueError("Initialization interval must contain both IMU and GNSS samples.")
    time = imardata.imutime[idximu]
    rpydata = imardata.rpy_ned[idximu,:]
    gpsdata = imardata.gps_lla[idxgps,:]

    acc = imardata.acc
    omg = imardata.omg

    # 1.1 TODO Mean lattitude, longitude, altitude
    Long_b_old = np.mean(gpsdata[:,0])
    Lat_b_old = np.mean(gpsdata[:,1])
    h_b_old = np.mean(gpsdata[:,2])

    lla0 = np.array( [Long_b_old, Lat_b_old, h_b_old] )

    # 1.2. TODO Compute initial velocity (North, East, Down [m s^-1])
    v0 = np.array( [0, 0, 0] )

    # 1.3 TODO Compute initial attitude/coordinate rotation matrix (mean value)
    rpy0 =   [np.mean(rpydata[:,0]) , np.mean(rpydata[:,1]), np.mean(rpydata[:,2])]  # euler angles [roll, pitch yaw]

    # TODO Compute rotation matrix from Euler angles
    phi, theta, psi = rpy0[0], rpy0[1], rpy0[2]
    c_phi, s_phi = np.cos(phi), np.sin(phi)
    c_theta, s_theta = np.cos(theta), np.sin(theta)
    c_psi, s_psi = np.cos(psi), np.sin(psi)

    C_bn = np.array([
        [c_theta * c_psi,s_phi * s_theta * c_psi - c_phi * s_psi, c_phi * s_theta * c_psi + s_phi * s_psi],
        [c_theta * s_psi,  s_phi * s_theta * s_psi + c_phi * c_psi,  c_phi * s_theta * s_psi - s_phi * c_psi],
        [-s_theta,s_phi * c_theta,c_phi * c_theta]
    ])

    # TODO Compute empirical gravity vector (= mean) used later for velocity update, (eq. 12)
    acc_stat = acc[idximu,:]
    g_emp = np.sqrt(np.mean(acc_stat[:,0]) **2 + np.mean(acc_stat[:,1])**2 + np.mean(acc_stat[:,2]) **2 )

    # Gyro bias (not needed here)
    b_omg = np.array( [np.median(omg[:,0]), np.median(omg[:,1]), np.median(omg[:,2])] )

    # Dictionary for initialization
    initialization = {
        'time0': time[-1], # float
        'lla0': lla0,      # np.array (3,)
        'v0': v0,          # np.array (3,)
        'rpy0': rpy0,      # np.array (3,)
        'C_bn0': C_bn,     # np.array (3,3)
        'g_emp': g_emp,    # float
        'b_omg': b_omg     # np.array (3,)
    }

    return initialization

def vec2skewmat(x):
    """
    Computes the skew-symmetric matrix from a 3-element vector.

    Input:
        x (numpy.ndarray): A 3-element vector (shape: (3,)), representing the axis.

    Output:
        S_x (numpy.ndarray): A 3x3 skew-symmetric matrix.
    """

    # TODO Setup skew symmetric matrix

    S_x = np.array( [ 
        [ 0 , -x[2] , x[1]],
        [x[2], 0 , -x[0]],
        [-x[1], x[0], 0 ]
        ])
    
    return S_x


def Rotmat2Euler( rotmat ):
        
    """
    Computes Euler angles from input rotation matrix.

    Input:
        rotmat (numpy.ndarray): A 3x3 matrix (shape: (3,3)), representing the rotation matrix.

    Output:
        rpy (numpy.ndarray): A 3x1 vector representing the euler angles.
    """

    roll  = np.arctan2( rotmat[2,1], rotmat[2,2] )
    pitch = np.arctan2( -rotmat[2,0], np.sqrt(rotmat[2,1]**2 + rotmat[2,2]**2) )
    yaw   = np.arctan2( rotmat[1,0], rotmat[0,0] )

    rpy = np.array([roll, pitch, yaw])
        
    return rpy


def rotation_update(omg_i,
                    Lat_b_old,
                    h_b_old,
                    C_b_n_old,
                    v_eb_n_old,
                    tau,
                    c_grs80):
    
    """
    Computes the rotation updates of the strapdown based on the input variables.

    Input:
        omg_i (numpy.ndarray, shape (3,)):      angular rate measurement.
        Lat_b_old (float):                      old latitude of the system
        h_b_old (float):                        old altitude of the system
        C_b_n_old (numpy.ndarray, shape (3,3)): old rotation of the system.
        v_eb_n_old (numpy.ndarray, shape (3,)): old velocity of the system
        tau (float):                            time increment of the angular rate measurement
        c_grs80 (struct):                       GRS80 ellipsoid parameters

    Output:
        C_b_n_new (numpy.ndarray, shape (3,3)): new rotation of the system.
        OM_en_n (numpy.ndarray, shape (3,3)):   skew symmetric matrix for transport rate
        OM_ie_n (numpy.ndarray, shape (3,3)):   matrix for Earth rotation rate
    """    
    
    # TODO Determine current curvature radii of the ellipsoid (eq. 8 & 9)
    R_e =    c_grs80.a /  (np.sqrt (1 - c_grs80.e **2 * np.sin(Lat_b_old) ** 2) ) 
    R_n =   ( c_grs80.a *(1 - c_grs80.e **2 ) ) / ( ((1 - c_grs80.e **2 * np.sin(Lat_b_old) ** 2)) ** (1.5) )
    
    # TODO Determine vector for transport rate (eq. 7)
    w_en_n = np.array([
                        v_eb_n_old[1] / (R_e + h_b_old)  
                      , -v_eb_n_old[0] / (R_n + h_b_old),
                       -v_eb_n_old[1] * np.tan(Lat_b_old) / (R_e + h_b_old)
                      ])

    # TODO Set up skew symmetric matrix for transport rate (eq. 6)
    OM_en_n = vec2skewmat( w_en_n ) 

    # TODO Set up matrix for Earth's rotation rate (eq. 5)
    OM_ie_n = c_grs80.w_ie * np.array([ 
                                        [ 0 , np.sin(Lat_b_old), 0],
                                        [-np.sin(Lat_b_old), 0 , -np.cos(Lat_b_old)],
                                        [0 , np.cos(Lat_b_old), 0]
                                         ])
    
    # Skew symmetric matrix of gyro measurements (eq. 4)
    OM_ib_b = vec2skewmat(omg_i) 
    
    # TODO Update rotation matrix (eq. 3)
    C_b_n_new = C_b_n_old @ (np.eye(3) + OM_ib_b *tau ) - (OM_ie_n + OM_en_n) @ C_b_n_old * tau

    return C_b_n_new, OM_en_n, OM_ie_n 




def velocity_update(C_b_n_old,
                    C_b_n_new,
                    v_eb_n_old,
                    acc_i,
                    g_emp,
                    OM_ie_n,
                    OM_en_n,
                    tau) -> float:
    """
    Computes the rotation updates of the strapdown based on the input variables.

    Input:
        C_b_n_old (numpy.ndarray, shape (3,3)): old rotation of the system.
        C_b_n_new (numpy.ndarray, shape (3,3)): new rotation of the system.
        v_eb_n_old (numpy.ndarray, shape (3,)): old velocity of the system.
        acc_i (numpy.ndarray, shape (3,)):      acceleration measurement.
        g_emp (float):                          gravity from initialization.
        OM_ie_n (numpy.ndarray, shape (3,3)):   matrix for Earth rotation rate.
        OM_en_n (numpy.ndarray, shape (3,3)):   skew symmetric matrix for transport rate.
        tau (float):                            time increment of the angular rate measurement.

    Output:
        v_eb_n_new (numpy.ndarray, shape (3,3)): new rotation of the system.
    """

    # TODO Specific force frame transformation (eq. 10)
    f_ib_n = 0.5 *( C_b_n_old + C_b_n_new) @ acc_i


    # Set up local gravity vector (eq. 12)
    g_b_n = np.array( [0.0, 0.0, 0.0] ) # edited this part instead of [0,0,0] to avoid truncating the g_emp v
                                        # when inserted in the array.
    g_b_n[2] = g_emp
        
    # TODO Velocity update (eq. 11)
    v_eb_n_new = v_eb_n_old + ( (f_ib_n + g_b_n) - (OM_en_n + 2 * OM_ie_n ) @ v_eb_n_old) * tau
    
    return v_eb_n_new






def position_update(Lat_b_old,
                    Long_b_old,
                    h_b_old,
                    v_eb_n_old,
                    v_eb_n_new,
                    c_grs80,
                    tau):

    """
    Computes the rotation updates of the strapdown based on the input variables.

    Input:
        Lat_b_old (float):                      old latitude of the system.
        Long_b_old (float):                     old longitude of the system.
        h_b_old (float):                        old altitude of the system.
        v_eb_n_old (numpy.ndarray, shape (3,)): old velocity of the system.
        v_eb_n_new (numpy.ndarray, shape (3,)): new velocity of the system.
        c_grs80 (struct):                       dataclass containing grs80 ellissoid constants.
        tau (float):                            time increment of the angular rate measurement.

    Output:
        Lat_b_new (float): new latude of the system.
        Long_b_new (float): new longitude of the system
        h_b_new (float): new height of the system
    """

    # TODO Determine current curvature radii of the ellipsoid (eq. 8 & 9)
    R_e =    c_grs80.a /  (np.sqrt (1 - c_grs80.e **2 * np.sin(Lat_b_old) ** 2) ) 
    R_n =   ( c_grs80.a *(1 - c_grs80.e **2 ) ) / ( ((1 - c_grs80.e **2 * np.sin(Lat_b_old) ** 2)) ** (1.5) )

    # TODO Update ellipsoid height (eq. 13)
    h_b_new = h_b_old - (tau/2) *( v_eb_n_old[2] + v_eb_n_new[2])
    
    # TODO Update lattitude (eq. 14)
    Lat_b_new = Lat_b_old + (tau /2) * ( (v_eb_n_old[0] / (R_n + h_b_old))  + v_eb_n_new[0] / (R_n + h_b_new)  )
    
    # TODO Calculate new curvature radius in the East direction (R_e_new)
    R_e_new  =    c_grs80.a /  (np.sqrt (1 - c_grs80.e **2 * np.sin(Lat_b_new) ** 2) )
    
    # TODO Update longitude (eq. 15)
    Long_b_new = Long_b_old + (tau /2) * (v_eb_n_old[1] / ( (R_e + h_b_old) * np.cos(Lat_b_old) ) 
                                          + v_eb_n_new[1] / ( (R_e_new + h_b_new) * np.cos(Lat_b_new) ) )

    return Lat_b_new, Long_b_new, h_b_new




def refell(sys):
    # REFELL  Computes reference ellispoid parameters.
    # Version: 1 Jun 04
    # Useage:  [a,b,e2,finv]=refell(type)
    # Input:   type - reference ellipsoid type (char)
    #                 GRS80 = Geodetic Reference System 1980
    #                 WGS84 = World Geodetic System 1984
    # Output:  a    - major semi-axis (m)
    #          b    - minor semi-axis (m)
    #          e2   - eccentricity squared
    #          finv - inverse of flattening

    if (sys =='GRS80'):
      a=6378137.0
      finv=298.257222101
    elif (sys =='WGS84'):
      a=6378137.0
      finv=298.257223563
    else:
      raise ValueError(f"Unsupported reference ellipsoid: {sys}")

    f=1/finv
    b=a*(1-f)
    e2=1-(1-f)**2

    return a, b, e2, finv

def ell2utm(lon,lat,Zone):
    
    # function [N,E,Zone]=ell2utm(lat,lon,a,e2,lcm)
    # ELL2UTM  Converts ellipsoidal coordinates to UTM.
    #   UTM northing and easting coordinates in a 6 degree
    #   system.  Zones begin with zone 1 at longitude 180E
    #   to 186E and increase eastward.  Formulae from E.J.
    #   Krakiwsky, "Conformal Map Projections in Geodesy",

    # Useage:  [N,E,Zone]=ell2utm(lat,lon,a,e2,lcm)
    #          [N,E,Zone]=ell2utm(lat,lon,a,e2)
    #          [N,E,Zone]=ell2utm(lat,lon,lcm)
    #          [N,E,Zone]=ell2utm(lat,lon)
    # Input:   lat - vector of latitudes (rad)
    #          lon - vector of longitudes (rad)
    #          a   - ref. ellipsoid major semi-axis (m); default GRS80
    #          e2  - ref. ellipsoid eccentricity squared; default GRS80
    #          lcm - central meridian; default = standard UTM def'n
    # Output:  N   - vector of UTM northings (m)
    #          E   - vector of UTM eastings (m)
    #          Zone- vector of UTM zones

    # variable to save UTM north east
    [a, b, e2, finv] = refell('GRS80')

    lcm = (Zone*6-183) * (np.pi/180)    # ML --> lcm=deg2rad(Zone*6-183);

    ko=0.9996                 # Scale factor
    No = np.where(lat < 0, 1e7, 0.0)  # False northing in the southern hemisphere
    Eo=500000                 # False easting

    # Normalize longitude offset to [-pi, pi) before projection.
    lam = (lon - lcm + np.pi) % (2 * np.pi) - np.pi

    f = 1 - np.sqrt(1 - e2)
    RN = a / ((1 - e2 * np.sin(lat)**2))**0.5
    RM = a*(1-e2)/(1-e2 * np.sin(lat)**2)**1.5
    t = np.tan(lat)
    h = np.sqrt((e2*np.cos(lat)**2) / (1 - e2))
    n = f/(2-f)

    a0=1+n**2 / 4+n**4 / 64
    a2=1.5*(n-n**3/8)
    a4=15/16*(n**2-n**4/4)
    a6=35/48*n**3
    a8=315/512*n**4

    s=a/(1+n)*(a0*lat-a2*np.sin(2*lat)+a4*np.sin(4*lat)-a6*np.sin(6*lat)+a8*np.sin(8*lat))

    E1=lam * np.cos(lat)
    E2=lam**3 * np.cos(lat)**3/6 * (1-t**2+h**2)
    E3=lam**5 * np.cos(lat)**5/120 * (5-18*t**2+t**4+14*h**2-58*t**2*h**2+13*h**4+4*h**6-64*t**2*h**4-24*t**2*h**6)
    E4=lam**7 * np.cos(lat)**7/5040*(61-479*t**2+179*t**4-t**6)

    E=Eo + ko*RN*(E1 + E2 + E3 + E4)

    N1=lam**2/2 * np.sin(lat) * np.cos(lat)
    N2=lam**4/24 * np.sin(lat) * np.cos(lat)**3*(5-t**2+9*h**2+4*h**4)
    N3=lam**6/720 * np.sin(lat) * np.cos(lat)**5*(61-58*t**2+t**4+270*h**2-330*t**2*h**2+445*h**4+324*h**6-680*t**2*h**4+88*h**8-600*t**2*h**6-192*t**2*h**8)
    N4=lam**8/40320*np.sin(lat)*np.cos(lat)**7*(1385-311*t**2+543*t**4-t**6)

    N=No + ko*RN*(s/RN + N1 + N2 + N3 + N4)

    return N,E


def plot_xyz( strapdown_utm, gpsstates ):

    # utm offset
    utm_0 = np.array([strapdown_utm[:,1].min(), strapdown_utm[:,2].min(), strapdown_utm[:,3].min()])

    strapdown_utm[:,1] -= utm_0[0]
    strapdown_utm[:,2] -= utm_0[1]
    strapdown_utm[:,3] -= utm_0[2]

    gpsstates[:,1] -= utm_0[0]
    gpsstates[:,2] -= utm_0[1]
    gpsstates[:,3] -= utm_0[2]

    # Perform interpolation
    f_e = interpolate.interp1d(strapdown_utm[:,0], strapdown_utm[:,1])
    f_n = interpolate.interp1d(strapdown_utm[:,0], strapdown_utm[:,2])
    f_a = interpolate.interp1d(strapdown_utm[:,0], strapdown_utm[:,3])

    # Interpolated to gps timestamps
    strapdown_utm_i = np.c_[gpsstates[:,0], f_e(gpsstates[:,0]), f_n(gpsstates[:,0]), f_a(gpsstates[:,0])]

    # ################################################################################
    # East North plot

    fig = go.Figure()

    # Height gps
    fig.add_trace(go.Scatter(
        x=gpsstates[:,1],
        y=gpsstates[:,2],
        mode='markers',
        name='gps',
        marker=dict(color='black')
    ))

    # Height strapdown
    fig.add_trace(go.Scatter(
        x=strapdown_utm_i[:,1],
        y=strapdown_utm_i[:,2],
        mode='markers',
        name='strapdown',
        marker=dict(color='red')
    ))

    # Set axes to be equal
    fig.update_layout(
        title='Strapdown Trajectory and GPS Track in UTM',
        height=600,
        xaxis=dict(scaleanchor='y'),
        xaxis_title='East (m)',
        yaxis_title='North (m)'
    )
    
    fig.show()
    
    # ################################################################################


    # ################################################################################
    # Height plot

    fig = go.Figure()

    # Height gps
    fig.add_trace(go.Scatter(
        x=gpsstates[:,0],
        y=gpsstates[:,3],
        mode='markers',
        name='height gps',
        marker=dict(color='black')
    ))

    # Height strapdown
    fig.add_trace(go.Scatter(
        x=strapdown_utm_i[:,0],
        y=strapdown_utm_i[:,3],
        mode='markers',
        name='height strapdown',
        marker=dict(color='red')
    ))

    # Update layout
    fig.update_layout(
        height=600,
        title='Height Strapdown vs. GPS',
        xaxis_title='Time (s)',
        yaxis_title='Height (m)',
        showlegend=True,
        xaxis=dict(range=[strapdown_utm_i[:,0].min(), strapdown_utm_i[:,0].max()]) )
    
    fig.show()
    
    # ################################################################################

def plot_rpy(states, rpystates):

    droll = rpystates[::10,1] - states[::10,7]
    dpitch = rpystates[::10,2] - states[::10,8]
    dyaw = rpystates[::10,3] - states[::10,9]

    droll_wrapped = (droll + np.pi) % (2 * np.pi) - np.pi
    dpitch_wrapped = (dpitch + np.pi) % (2 * np.pi) - np.pi
    dyaw_wrapped = (dyaw + np.pi) % (2 * np.pi) - np.pi

    # ################################################################################
    # Roll Pitch Yaw plot

    fig = go.Figure()

    # Roll
    fig.add_trace(go.Scatter(
        x=states[::10,0],
        y=np.rad2deg(droll_wrapped),
        mode='markers',
        name='roll',
        marker=dict(color='red')
    ))

    # Pitch
    fig.add_trace(go.Scatter(
        x=states[::10,0],
        y=np.rad2deg(dpitch_wrapped),
        mode='markers',
        name='pitch',
        marker=dict(color='green')
    ))

    # Yaw
    fig.add_trace(go.Scatter(
        x=states[::10,0],
        y=np.rad2deg(dyaw_wrapped),
        mode='markers',
        name='yaw',
        marker=dict(color='blue')
    ))


     # Update layout
    fig.update_layout(
        height=600,
        title='Roll, Pitch, Yaw Differences Strapdown vs. Reference',
        xaxis_title='Time (s)',
        yaxis_title='Delta (deg)',
        showlegend=True,
        xaxis=dict(range=[states[:,0].min(), states[:,0].max()]) )

    fig.show()




