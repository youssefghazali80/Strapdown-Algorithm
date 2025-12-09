import scipy.io
import importlib
import numpy as np
import functions

import plotly.graph_objects as go

importlib.reload(functions)
from functions import ell2utm


class IMARdata:
    def __init__(self):
        
        # GPS data 
        self.gps = [] # gps struct
        self.gpstime = np.empty( (0,1), dtype = float) # GPS time
        self.gps_lla = np.empty( (0,3), dtype = float) # longitude, latitude, altitude
        self.gps_utm = np.empty( (0,3), dtype = float) # east, north, altitude

        # IMU data
        self.imu = [] # imu struct
        self.imutime = np.empty( (1,0), dtype = float) # IMU time
        self.acc = np.empty( (0,3), dtype = float)     # acceleration
        self.omg = np.empty( (0,3), dtype = float)     # angular velocity
        self.rpy_ned = np.empty( (0,3), dtype = float) # roll pitch yaw (reference)

    # Read .mat file
    def readIMAR(self, filelocation, correctedIMUdata ):

        data = scipy.io.loadmat( filelocation )

        # GPS data
        gpsdata = data['gps']
        gps_time = gpsdata['gps_time'][0,0]
        self.gpstime = gps_time[:,0]
        self.gps_lla = gpsdata['gps_xyz'][0,0] # longitude, latitude, altitude

        # Get utm coordinates from lla
        N,E = ell2utm( self.gps_lla[:,0], self.gps_lla[:,1], 32 * np.ones(len(self.gps_lla[:,0])) )
        self.gps_utm = np.c_[E,N,self.gps_lla[:,2]]

        # IMU data
        imudata = data['imu']
        imu_time = imudata['imu_time'][0,0]
        self.imutime = imu_time[:,0]
        self.rpy_ned = imudata['rpy_ned'][0,0]
        
        if ( correctedIMUdata == True ):
            self.acc   = imudata['acc_corr'][0,0]
            self.omg = imudata['omg_corr'][0,0]
        else:
            self.acc   = imudata['acc_ib_b'][0,0]
            self.omg = imudata['omg_ib_b'][0,0]
        
        # Substract first timestamp
        t0 = self.imutime[0]
        self.imutime -= t0
        self.gpstime -= t0


    
    def cut_by_time(self, time_interval = [0,0]):

        imar_data_ret = IMARdata()

        idximu = np.where((self.imutime>time_interval[0]) & (self.imutime<time_interval[1]) )[0]
        idxgps = np.where((self.gpstime>time_interval[0]) & (self.gpstime<time_interval[1]) )[0]

        imar_data_ret.imutime = self.imutime[idximu]
        imar_data_ret.acc = self.acc[idximu,:]
        imar_data_ret.omg = self.omg[idximu,:]
        imar_data_ret.rpy_ned = self.rpy_ned[idximu,:]

        imar_data_ret.gpstime = self.gpstime[idxgps]
        imar_data_ret.gps_lla = self.gps_lla[idxgps,:]
        imar_data_ret.gps_utm = self.gps_utm[idxgps,:]

        # Reset timestamps
        t0 = imar_data_ret.imutime[0]
        imar_data_ret.imutime -= t0
        imar_data_ret.gpstime -= t0

        return imar_data_ret



    def plot_acc(self, time_init = np.array([0,0])):
            
        fig = go.Figure()

        # Add angular rate x
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=self.acc[::10, 0],
            mode='markers',
            name='X',
            marker=dict(color='red')
        ))

        # Add angular rate y
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=self.acc[::10, 1],
            mode='markers',
            name='Y',
            marker=dict(color='green')
        ))

        # Add angular rate z
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=self.acc[::10, 2],
            mode='markers',
            name='Z',
            marker=dict(color='blue')
        ))

        # Add overlay rectangle for time_init span
        fig.add_shape(
            dict(
                type="rect",
                xref='x',
                yref='paper',
                x0=time_init[0],
                x1=time_init[1],
                y0=0,
                y1=1,
                fillcolor='rgba(255, 0, 0, 0.3)',
                line=dict(width=0),
                layer='below',
                showlegend=True,
                name='Initialization'
            )
        )

        # Update layout
        fig.update_layout(
            height=600,
            title='Acceleration',
            xaxis_title='Time (s)',
            yaxis_title='Acceleration (m/s^2)',
            showlegend=True,
            xaxis=dict(range=[self.imutime.min(), self.imutime.max()])
        )

        fig.show()

    def plot_omg(self, time_init=np.array([0, 0])):

        fig = go.Figure()

        # Add angular rate x
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=np.rad2deg(self.omg[::10, 0]),
            mode='markers',
            name='X',
            marker=dict(color='red')
        ))

        # Add angular rate y
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=np.rad2deg(self.omg[::10, 1]),
            mode='markers',
            name='Y',
            marker=dict(color='green')
        ))

        # Add angular rate z
        fig.add_trace(go.Scatter(
            x=self.imutime[::10],
            y=np.rad2deg(self.omg[::10, 2]),
            mode='markers',
            name='Z',
            marker=dict(color='blue')
        ))

        # Add overlay rectangle for time_init span
        fig.add_shape(
            dict(
                type="rect",
                xref='x',
                yref='paper',
                x0=time_init[0],
                x1=time_init[1],
                y0=0,
                y1=1,
                fillcolor='rgba(255, 0, 0, 0.3)',
                line=dict(width=0),
                layer='below',
                showlegend=True,
                name='Initialization'
            )
        )

        # Update layout
        fig.update_layout(
            height=600,
            title='Angular Rate',
            xaxis_title='Time (s)',
            yaxis_title='Angular Rate (deg/s)',
            showlegend=True,
            xaxis=dict(range=[self.imutime.min(), self.imutime.max()])
        )

        fig.show()



  
    def plot_gps_utm(self):

        fig = go.Figure()

        # Plot GPS points
        fig.add_trace(go.Scatter(
            x=self.gps_utm[:, 0],
            y=self.gps_utm[:, 1],
            mode='markers',
            marker=dict(color='black'),
            name='gps'
        ))

        # Plot start point
        fig.add_trace(go.Scatter(
            x=[self.gps_utm[0, 0]],
            y=[self.gps_utm[0, 1]],
            mode='markers',
            marker=dict(color='green', size=20, symbol='star'),
            name='start'
        ))

        # Plot end point
        fig.add_trace(go.Scatter(
            x=[self.gps_utm[-1, 0]],
            y=[self.gps_utm[-1, 1]],
            mode='markers',
            marker=dict(color='red', size=20, symbol='star'),
            name='end'
        ))

        # Layout settings
        fig.update_layout(
            autosize=True,
            xaxis_title='UTM east (m)',
            yaxis_title='UTM north (m)',
            yaxis=dict(scaleanchor='x'),  # Equal aspect ratio
            legend=dict(x=0.01, y=0.99),
            title='GPS UTM Trajectory'
        )

        fig.show()