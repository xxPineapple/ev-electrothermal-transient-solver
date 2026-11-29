import numpy as np
from scipy.interpolate import RegularGridInterpolator, interp1d

# PARAMETER


Q_cell = 50
V_min = 2.8
V_max = 4.2
N_s = 96
N_p = 2
Q_pack = 100
V_pack_nom = 356.16
E_pack_nom = 35.62

soc_grid = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
Temp_grid = [10.0, 25.0, 40.0]
Cell_OCV_grid = [3.050, 3.420, 3.530, 3.600, 3.650, 3.710, 3.790, 3.890, 4.000, 4.100, 4.195]

R0_grid = np.array([
  [4.80, 2.50, 1.65],
  [3.90, 2.05, 1.38],
  [3.40, 1.80, 1.22],
  [3.15, 1.68, 1.15],
  [3.00, 1.60, 1.10],
  [2.95, 1.56, 1.08],
  [2.95, 1.55, 1.07],
  [3.00, 1.58, 1.09],
  [3.10, 1.63, 1.12],
  [3.25, 1.72, 1.18],
  [3.50, 1.85, 1.26]
])

R1_grid = np.array([
  [3.60, 1.80, 1.10],
  [2.90, 1.45, 0.90],
  [2.40, 1.20, 0.75],
  [2.15, 1.08, 0.68],
  [2.00, 1.00, 0.63],
  [1.95, 0.96, 0.60],
  [1.95, 0.95, 0.60],
  [2.00, 0.98, 0.62],
  [2.10, 1.05, 0.66],
  [2.30, 1.15, 0.72],
  [2.60, 1.30, 0.82]
])

C1_grid = np.array([
  [4200, 7500, 11000],
  [5200, 9200, 13500],
  [6200, 11000, 16000],
  [6800, 12000, 17500],
  [7200, 12800, 18500],
  [7500, 13200, 19000],
  [7500, 13300, 19200],
  [7300, 12900, 18600],
  [6900, 12200, 17600],
  [6300, 11200, 16200],
  [5500, 9800, 14200]
])

R2_grid = np.array([
  [5.50, 2.70, 1.60],
  [4.30, 2.10, 1.25],
  [3.60, 1.75, 1.05],
  [3.20, 1.55, 0.93],
  [3.00, 1.45, 0.87],
  [2.90, 1.40, 0.84],
  [2.90, 1.40, 0.84],
  [3.00, 1.45, 0.87],
  [3.20, 1.55, 0.93],
  [3.55, 1.72, 1.03],
  [4.10, 2.00, 1.20]
])

C2_grid = ([
  [28000, 52000, 82000],
  [36000, 66000, 104000],
  [43000, 78000, 122000],
  [48000, 87000, 136000],
  [51000, 93000, 145000],
  [53000, 96000, 150000],
  [53000, 96000, 150000],
  [51000, 93000, 145000],
  [48000, 87000, 136000],
  [44000, 79000, 124000],
  [38000, 69000, 108000]
])

# INTERPOLATORS


def ECM_Interpolator (soc_grid, Temp_grid, Cell_OCV_grid, R0_grid,R1_grid,C1_grid,R2_grid,C2_grid):
  get_ocv = interp1d(soc_grid,Cell_OCV_grid,kind = 'linear', bounds_error = False, fill_value = (Cell_OCV_grid[0], Cell_OCV_grid[-1]))
  grid_axis = (soc_grid,Temp_grid)
  get_r0 = RegularGridInterpolator(grid_axis,R0_grid,bounds_error=False,fill_value=None)
  get_r1 = RegularGridInterpolator(grid_axis,R1_grid,bounds_error=False,fill_value=None)
  get_r2 = RegularGridInterpolator(grid_axis,R2_grid,bounds_error=False,fill_value=None)
  get_c1 = RegularGridInterpolator(grid_axis,C1_grid,bounds_error=False,fill_value=None)
  get_c2 = RegularGridInterpolator(grid_axis,C2_grid,bounds_error=False,fill_value=None)
  def get_param(soc,temp):
    ocv = float(get_ocv(soc))
    point = np.array([[soc,temp]])
    r0 = float(get_r0(point)[0])
    r1 = float(get_r1(point)[0])
    r2 = float(get_r2(point)[0])
    c1 = float(get_c1(point)[0])
    c2 = float(get_c2(point)[0])
    return ocv, r0, r1,r2, c1, c2
  return get_param

get_ecm_variable = ECM_Interpolator(soc_grid, Temp_grid, Cell_OCV_grid, R0_grid,R1_grid,C1_grid,R2_grid,C2_grid)

# INITIALIZATION

soc= 0.8
temp = 25
v_rc1 = 0
v_rc2 = 0 

# HPPC TEST PROFILE

test_time = [0, 60, 60.01, 70, 70.01, 370, 370.1, 380, 380.1, 680]
test_current = [0, 0, -100, -100, 0, 0, 75, 75, 0, 0]

result_log = {
  "time":[],
  "current":[],
  "soc":[],
  "ocv":[],
  "v_term":[],
  "r0":[],
  "r1":[],
  "r2":[],
  "c1":[],
  "c2":[],
}

# SIMULATION
for i in range(len(test_time)):
  t = test_time[i]
  I = test_current[i]
  if i == 0:
    dt = 0.0
  else:
    dt = test_time[i]-test_time[i-1]
  soc = soc + (I*dt)/(Q_cell * 3600)
  soc = np.clip(soc,0.0,1.0)
  ocv,r0,r1,r2,c1,c2 = get_ecm_variable(soc,temp)
  if dt>0:
    tau_r1 = r1*c1
    tau_r2 = r2*c2
    v_rc1 = -v_rc1 * np.exp(-dt/tau_r1) + r1* (1 - np.exp(-dt/tau_r1))*I
    v_rc2 = -v_rc2 * np.exp(-dt/tau_r2) + r2* (1 - np.exp(-dt/tau_r2))*I
  v_term = ocv + (I*r0) + v_rc1 + v_rc2
  result_log["time"].append(t)
  result_log["current"].append(I)
  result_log["soc"].append(soc)
  result_log["ocv"].append(ocv)
  result_log["v_term"].append(v_term)
  result_log["r0"].append(r0)
  result_log["r1"].append(r1)
  result_log["r2"].append(r2)
  result_log["c1"].append(c1)
  result_log["c2"].append(c2)

# SCALING TO PACK LEVEL

cell_v_term = np.array(result_log["v_term"])
cell_ocv    = np.array(result_log["ocv"])
cell_soc    = np.array(result_log["soc"])
cell_r0     = np.array(result_log["r0"])
cell_r1     = np.array(result_log["r1"])
cell_r2     = np.array(result_log["r2"])
cell_c1     = np.array(result_log["c1"])
cell_c2     = np.array(result_log["c2"])
cell_I = np.array(test_current)
pack_soc = cell_soc
pack_ocv = cell_ocv * N_s
pack_v_term = cell_v_term * N_s
pack_current = cell_I * N_p
pack_capacity_ah = Q_cell*N_p
pack_r0 = cell_r0 * (N_s / N_p)
pack_r1 = cell_r1 * (N_s / N_p)
pack_r2 = cell_r2 * (N_s / N_p)
pack_c1 = cell_c1 * (N_p / N_s)
pack_c2 = cell_c2 * (N_p / N_s)


print(f"End SOC:{result_log['soc'][-1]:.4f} | End Terminal Voltage: {result_log['v_term'][-1]:.3f}V")
print(f"Pack SOC:{pack_soc[-1]:.4f} | Pack Terminal Voltage : {pack_v_term[-1]:.3f}V")