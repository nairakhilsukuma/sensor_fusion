from numba import njit, prange
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm, inv

# Writing the simulation
## Simulation parameters
m = 1.0  # (kg)
b = 1.0  # (kg/s)
k = 10.0  # (N/m)


#Utility function
# Discrete Integration

#@njit
def simulate_system_continuous(A, B, C, D, X0, f, dt, tEnd):
    T = 0.0
    X = X0
    #Initialize shape of trajectories
    X_traj = np.zeros([X.shape[0], int(tEnd/dt)])    
    y_traj = np.zeros([C.shape[0], int(tEnd/dt)])   
    for t in range(int(tEnd/dt)):
        T = T + dt
        Xdot = A @ X + B*f
        y = C @ X + D*f #Here y is computed earlier than the state update, as it is the output at the current time step
        X = X + Xdot * dt #State update
        X_traj[:, t] = X
        y_traj[:, t] = y[0]
    return X_traj, y_traj

#@njit
def simulate_system_discrete(A, B, C, D, X0, f, dt, tEnd):
    T = 0.0
    X = X0
    #Initialize shape of trajectories
    X_traj = np.zeros([X.shape[0], int(tEnd/dt)])    
    y_traj = np.zeros([C.shape[0], int(tEnd/dt)])   
    for t in range(int(tEnd/dt)):
        T = T + dt
        F = expm(A*dt)
        if np.linalg.det(A) != 0: #Condition to check if inverse of A exists
            G =np.matmul(F,np.matmul((np.identity(2)-expm(-A*dt)),np.matmul(inv(A),B)))
        y = C @ X + D * f #Here y is computed earlier than the state update, as it is the output at the current time step
        X = F @ X + G * f
        X_traj[:, t] = X
        y_traj[:, t] = y[0]
    return X_traj, y_traj


# Considering measurement average zero only
def NormalEquationSol(Hmatrix,Ymatrix):
  HT = np.transpose(Hmatrix)
  Xmatrix = np.matmul(np.linalg.inv(np.matmul(HT,Hmatrix)),np.matmul(HT,Ymatrix))
  return Xmatrix
  

def LRBestFitSolution(Dataset):
    # Dataset (y,x) pairs
    data = np.array(Dataset)
    Hmatrix = np.column_stack((data[:,1],np.ones_like(data[:,1])))
    Ymatrix = data[:,0].reshape(-1,1)
    LineParam = NormalEquationSol(Hmatrix, Ymatrix)
    return LineParam.T[0]

# Considering measurement average zero and Noise Covariance included
def NormalCovEquationSol(Hmatrix, Rmatrix, Ymatrix):
  HT = np.transpose(Hmatrix)
  Pmatrix = np.linalg.inv(np.matmul(np.matmul(HT,np.linalg.inv(Rmatrix)),Hmatrix))
  Xmatrix = np.matmul(Pmatrix,np.matmul(HT,np.matmul(np.linalg.inv(Rmatrix),Ymatrix)))
  return Xmatrix, Pmatrix
  

def LRBestFitSolutionCov(Dataset):
    # Dataset (y,x, noise std) pairs
    data = np.array(Dataset)
    Hmatrix = np.column_stack((data[:,1], np.ones_like(data[:,1])))
    Rmatrix = np.diag(data[:,2]**2)
    Ymatrix = data[:,0].reshape(-1,1)
    LineParam, LineParamCov = NormalCovEquationSol(Hmatrix, Rmatrix, Ymatrix)
    return LineParam.T[0] , LineParamCov    


def plot_results(time, sim_output):
    position = sim_output[0, :]
    velocity = sim_output[1, :]
    plt.figure(figsize=(10, 6))
    plt.subplot(2,1,1)
    plt.plot(time, position)
    plt.xlabel('Time (s)')
    plt.ylabel('Position')
    plt.title('System Response')
    plt.grid(True)

    plt.subplot(2,1,2)
    plt.plot(time, velocity)
    plt.xlabel('Time (s)')
    plt.ylabel('Velocity')
    plt.grid(True)
    plt.show()


## State space matrices
A = np.array([[-b/m, -k/m],[1,0]])
B = np.array([1/m, 0])
C = np.array([[1,0],[0,1]])
D = np.array([[0]])

#Initialization
T = 0.0
X = np.array([0,0.2])   
f = 0
dt = 0.1
tEnd = 10.0 

#Execute the simulation
discrete_states, discrete_outputs = simulate_system_discrete(A, B, C, D, X, f, dt, tEnd)
continuous_states, continuous_outputs = simulate_system_continuous(A, B, C, D, X, f, dt, tEnd)

#Plotting the results
plot_results(np.arange(0, tEnd, dt), discrete_states)
plot_results(np.arange(0, tEnd, dt), continuous_states)

print("Completed simulation.")



