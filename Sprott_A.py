## Imports ###################################################################################################################################
##############################################################################################################################################
import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.integrate import solve_ivp
    
## Parameter Wiggling #W######################################################################################################################
##############################################################################################################################################    
def testObsTimes():
    """
    Hypothesize 50 may be enough to resolve central hole, 500 for bands? 1000 should def be enough.
    """
    trans_t = 10
    obs_ts = [100, 500, 1000, 1500]
    tstep = 0.3
    x0 = np.array([1.0, 1.0, 1.0])
    eps = 1e-6
    
    # Longest
    x, y, z = makeA(x0, trans_t, max(obs_ts), tstep, eps)

    # After Transient time for everyone
    T = np.arange(len(x)) * tstep

    # Make axis limits same
    pad = 0.05

    xmin, xmax, ymin, ymax, zmin, zmax = np.min(x), np.max(x), np.min(y), np.max(y), np.min(z), np.max(z)
    xrange = [xmin - (pad*(xmax - xmin)), xmax + (pad*(xmax - xmin))]
    yrange = [ymin - (pad*(ymax - ymin)), ymax + (pad*(ymax - ymin))]
    zrange = [zmin - (pad*(zmax - zmin)), zmax + (pad*(zmax - zmin))]

    # Adjacent plots
    fig = make_subplots(rows=1, cols=4, specs=[[{"type": "scene"}] * 4], subplot_titles=[f"Observation time = {t}" for t in obs_ts], horizontal_spacing=0.02)

    for i, obs_t in enumerate(obs_ts, start=1):
        # Trajectory from T to obs_t
        mask = T <= obs_t

        fig.add_trace(go.Scatter3d(x=x[mask], y=y[mask], z=z[mask], mode="lines", line=dict(color="deepskyblue", width=3), name=f"t = {obs_t}", showlegend=False), row=1, col=i)
        scene_name = f"scene{i}"
        fig.layout[scene_name].update(xaxis=dict(title="x", range=xrange), yaxis=dict(title="y", range=yrange), zaxis=dict(title="z", range=zrange), aspectmode="cube", camera=dict(eye=dict(x=1.6, y=1.6, z=1.2)))
        fig.update_layout(title=f"System A: Increasing Observation Time", width=1600, height=500, margin=dict(l=0, r=0, t=90, b=0))

    fig.write_html(f"A_compareObs2.html")
    
    
    
## System A ##################################################################################################################################
##############################################################################################################################################
def A(w):
    """
    System A: 
    dx/dt = y
    dy/dt = -x+yz
    dz/dt = 1-y^2
    
    Inputs: w.......(list) samples
    Outputs: wdot = xdot, ydot, zdot
    """
    x, y, z = w
    wdot = np.zeros(3)
    
    wdot[0] = y
    wdot[1] = -x+y*z
    wdot[2] = 1-y**2 
    
    return wdot
    
def makeA(x0, trans_t, obs_t, tstep, eps, ds):
    """
    Uses solve_ivp to let system approach attractor; returns trajectory x, y, z along attractor
    Inputs:  x0.........(np array) initial condition
             trans_t....(int) max time to integrate to for transient
             obs_t......(int) max time to integrate to *after* transient
             tstep......(int) time step for integration
             eps........(float) relative and absolute tolerance for solving ivp
             ds.........(float) change in position step size
    Outputs: x, y, z....(List, List, List) 3d mapping of attractor
    """
    transient = solve_ivp(lambda t, state: A(state), (1.0, 1.0 + trans_t), x0, method = "RK45", rtol = eps, atol = eps)
    
    # shape (3, number of timesteps) [0,:] is x, [1,:] is y, [2, :] is z
    # Build trajectory starting after transient
    x0 = transient.y[:, -1] 
    
    W = []
    T = []
    
    soln = solve_ivp(lambda t, w: A(w), (0.0, obs_t), x0, method = "RK45", rtol = eps, atol = eps, max_step = tstep)
    T = soln.t 
    W = soln.y.T 
    
    # get rid of duplicates
    T, idx = np.unique(T, return_index = True)
    W = W[idx]
    
    x = W[:, 0]
    y = W[:, 1]
    z = W[:, 2]
    
    # distances
    # The vision is find distances between adjacent points
    dW = np.diff(W, axis=0)
    lens = np.linalg.norm(dW, axis = 1)
    s = np.concatenate(([0.0], np.cumsum(lens))) # what
    s_unif = np.arange(0, s[-1], ds)             # equally spaced samples
    
    # Interpolating coordinates (Resampling)
    x = np.interp(s_unif, s, x)
    y = np.interp(s_unif, s, y)
    z = np.interp(s_unif, s, z)
    T_unif = np.interp(s_unif, s, T)
    
    
    # fig = go.Figure(data = [go.Scatter3d(x=x, y=y, z=z, mode="lines", line = dict(width = 3, color = T, colorscale = "viridis"))])
    fig = go.Figure(data = [go.Scatter3d(x=x, y=y, z=z, mode="lines", line = dict(width = 3, color = "deepskyblue"))])
    fig.update_layout(title = f"A: tt ={trans_t}, ot = {obs_t}", scene = dict(xaxis_title = "x", yaxis_title = "y", zaxis_title = "z"))
    fig.write_html(f"A_blue.html")

    return x, y, z, T_unif, s_unif
    
    
    
## MAIN ######################################################################################################################################
##############################################################################################################################################
if __name__ == "__main__":
    trans_t = 100 # increase to discard more transient (but lowkey system converges pretty fast)
    obs_t = 700  # increase to get longer trajectory (would like to show 10-50-100-500)
    tstep = 0.3  # Integration interval
    ds = 0.05    # Euclidean dist between samples
    x0 = np.array([1.0, 1.0, 1.0])
    eps = 1e-6
    
    x, y, z, T, S = makeA(x0, trans_t, obs_t, tstep, eps, ds)
    print(f"x: [{x.min():.3f}, {x.max():.3f}]")
    print(f"y: [{y.min():.3f}, {y.max():.3f}]")
    print(f"z: [{z.min():.3f}, {z.max():.3f}]")
    
    W_uniform = np.column_stack((x, y, z))

    distances = np.linalg.norm(
        np.diff(W_uniform, axis=0),
        axis=1
    )

    # print("Target spacing:", ds)
    # print("Mean spacing:", distances.mean())
    # print("Minimum spacing:", distances.min())
    # print("Maximum spacing:", distances.max())
    # testObsTimes()
    
