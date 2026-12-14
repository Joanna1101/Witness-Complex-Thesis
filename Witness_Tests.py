## IMPORTS ###################################################################################################################################
##############################################################################################################################################
from Witness_Complex import *
from Witness_Complex_CUDA import *
from Witness_Rips import *
from make_torus import *
from Sprott_Q import *
from Sprott_A import *
from Sprott_M import *
from prettytable import PrettyTable


## TORUS #####################################################################################################################################
##############################################################################################################################################
def torusTest():
    # Keep these the same
    R = 15
    r = 2
    w1 = 1
    p = (1+np.sqrt(5))/2
    q = 1
    n = 2000
    
    # so if you make plot true in torchy_cuda_yay it breaks everything. Idk why. OMP error?????
    x, y, z, t = make_torus(R, r, w1, p, q, 10e-3, n, "classical", False)
        
    # CHANGED: N landmarks should be some fraction of n probly
    print("Constructing Fuzzy Witness Complex")
    nland = round(n/5)
    (st, dim, vert, simplices, betti, lands) = fuzzy_witness_complex_CUDA(x, y, z, f"torus_n={n}_land={nland}", n_landmarks = nland, max_dim = 3, eps = 2, R = 3)
    
    table = PrettyTable()
    table.field_names = ["Type", "Dimension", "Vertices", "Simplices", "Betti Numbers"]
    table.add_row(["Torus", dim, vert, simplices, str(betti)])
    print(table)

## Q!!!!!! ###################################################################################################################################
##############################################################################################################################################
def QTestRips():
    f = 0.5
    d = 3.1
    trans_t = 10
    obs_t = 1000
    tstep = 0.3
    x0 = np.array([1.0, 1.0, 1.0])
    eps = 1e-6
    ds = 0.01

    print("Making Q")
    x, y, z, speeds, T, S = makeQ(x0, d, f, trans_t, obs_t, tstep, eps, ds)
    
    print("Constructing Fuzzy Witness Complex")
    nland = 500
    (st, dim, vert, simplices, betti, lands) = witness_rips(x, y, z, f"Q_Rips_nland{nland}_eps{eps}", n_landmarks = nland, max_dim = 3, eps = 0.5)
    print("made complex")
    
    # increasing eps hugely increases memory usage. makes sense, adding a bunch of extra connections
    
    table = PrettyTable()
    table.field_names = ["Type", "Dimension", "Vertices", "Simplices", "Betti Numbers"]
    table.add_row(["System Q!", dim, vert, simplices, str(betti)])
    print(table)

## A!!!!!! ###################################################################################################################################
##############################################################################################################################################
def ATestRips():
    trans_t = 10
    obs_t = 1000
    tstep = 0.3
    x0 = np.array([1.0, 1.0, 1.0])
    eps = 1e-6
    ds = 0.01

    print("Making A")
    x, y, z, T, S = makeA(x0, trans_t, obs_t, tstep, eps, ds)
    
    # TODO automate this epsioon based on attractor size
    print("Constructing Fuzzy Witness Complex")
    nland = 500
    (st, dim, vert, simplices, betti, lands) = witness_rips(x, y, z, f"A_Rips_nland{nland}_eps{eps}", n_landmarks = nland, max_dim = 3, eps = 0.8)
    print("made complex")
    
    # title rips 
    # differentiate epsilons
    
    # increasing eps hugely increases memory usage. makes sense, adding a bunch of extra connections
    
    table = PrettyTable()
    table.field_names = ["Type", "Dimension", "Vertices", "Simplices", "Betti Numbers"]
    table.add_row(["System A!", dim, vert, simplices, str(betti)])
    print(table)


## M!!!!!! ###################################################################################################################################
##############################################################################################################################################
def MTestRips():
    m = 1.7
    trans_t = 10
    obs_t = 1000
    tstep = 0.3
    x0 = np.array([0.05, 0.05, 0.05])
    eps = 1e-6
    ds = 0.01

    print("Making M")
    x, y, z, T, S = makeM(x0, m, trans_t, obs_t, tstep, eps, ds)
    
    print("Constructing Fuzzy Witness Complex")
    nland = 500
    (st, dim, vert, simplices, betti, lands) = witness_rips(x, y, z, f"M_Rips_nland{nland}_eps{eps}", n_landmarks = nland, max_dim = 3, eps = 0.5)
    print("made complex")
    
    # increasing eps hugely increases memory usage. makes sense, adding a bunch of extra connections
    
    table = PrettyTable()
    table.field_names = ["Type", "Dimension", "Vertices", "Simplices", "Betti Numbers"]
    table.add_row(["System M!", dim, vert, simplices, str(betti)])
    print(table)


## MAIN ######################################################################################################################################
##############################################################################################################################################
if __name__ == "__main__":
    print("Starting test")
    # torusTest()
    ATestRips()