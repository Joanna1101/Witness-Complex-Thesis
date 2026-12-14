## IMPORTS ###################################################################################################################################
##############################################################################################################################################
import torch
import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["text.usetex"] = False
import matplotlib.pyplot as plt
import gudhi as gd
from itertools import combinations

## HELPERS ###################################################################################################################################
##############################################################################################################################################
def plotComplex(witnesses, landmarks, st, name, max_dim, x, y, z):
    """
    Plots the simplicial complex    
    """
    fig = plt.figure(figsize=(8,8))
    ax = fig.add_subplot(111, projection='3d')

    # ax.scatter(witnesses[:,0], witnesses[:,1], witnesses[:,2], c = "blue", s=5, alpha=0.3, label = "Witnesses")
    ax.scatter(landmarks[:,0], landmarks[:,1], landmarks[:,2], c = "red", s=15, alpha= 0.8, label = "Landmarks")

    # Edges BETWEEN LANDMARKS
    for simplex in st.get_skeleton(max_dim):
        if len(simplex[0]) == 2:  # wtf is going on here
            i, j = simplex[0]
            p, q = landmarks[i], landmarks[j] 
            ax.plot([p[0], q[0]], [p[1], q[1]], [p[2], q[2]], 'k-', linewidth=0.5, alpha=0.3)

    ax.set_box_aspect([1,1,1])
    ax.legend(loc="upper right")
    plt.savefig(f"{name}.png")
    plt.close(fig)   
    
    fig = plt.figure(figsize=(8,8))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(x, y, z, color = "plum", alpha = 0.8, label = "trajectory")
    ax.scatter(landmarks[:,0], landmarks[:,1], landmarks[:,2], c = "red", s=10, alpha= 0.8, label = "Landmarks")
    ax.set_title("Landmarks only")
    plt.savefig(f"Landmarks_{len(landmarks)}.png")
    plt.close(fig)

## SIMPLEX TREE ##############################################################################################################################
##############################################################################################################################################
def make_distance_matrix(landmarks, witnesses, eps):
    """
    Constructs distance matrix btwn landmarks and witnesses
    Inputs:  landmarks....(np array)
             witnesses....(np array)
             eps..........(float) Radius for which a witness "witnesses"  a landmark
    Outputs: D............(CUDA tensor) distance if distance < R, otherwise -1.
    """
    L = torch.tensor(landmarks, dtype = torch.float32, device="cuda")
    W = torch.tensor(witnesses, dtype = torch.float32, device="cuda")
    distances = torch.cdist(L, W)                    # allocate memory here
    D = distances.masked_fill(distances > eps, -1.0) # avoids making second tensor instead of .where
    return D
    
def simplex_tree_rips(landmarks, witnesses, max_dim = 3, eps = 0):
    """
    Connects landmarks if they share a witness
    Inputs:  landmarks......(np array)
             witnesses......(np array)
             max_dim........(int) max simplex dimension
             eps............(float) radius for landmark-witness
    Outputs: st.............(simplex tree) [((landmark index), filtration)]
    """
    # Filtration: according to gudhi can't have filt value smaller than edge
    dim = 1
    filt = 1
    st = [] 
    st = [((i,), 0) for i in range(len(landmarks))] 
    
    # CUDA TENSOR!
    D = make_distance_matrix(landmarks, witnesses, eps)    

    # Pairwise compare landmarks
    if max_dim >= 2:
        witnessed = (D >= 0).float() # do this in make D
        
        # symmetric, diag counts num witnesses/landmark
        shared = witnessed @ witnessed.T # expensive
        
        # edges with lots of witnesses first
        edge_filt = torch.full_like(shared, float("inf"))
        mask = shared>0
        edge_filt[mask] = 1.0/shared[mask] 
        
        # keep only unique non-diag pairs of landmarks
        pair_mask = torch.triu(shared > 0, diagonal = 1) # boolean matrix, only need upper triangular part
        pairs = pair_mask.nonzero(as_tuple = False).cpu().tolist()    # gets indicies
        
        current_sims = []
        for i, j in pairs:
            current_sims.append((i, j))
            st.append(((i, j), edge_filt[i,j]))
                
        dim += 1        
        
    # need full adjacency matrix now
    adj = shared > 0
    adj.fill_diagonal_(False)   
    
    # Higher dimensions
    while dim <= max_dim:
        next_sims = []
        
        # Check edges between current simplices
        for sim in current_sims:
            common = adj[sim[0]].clone()
            
            for landmark in sim[1:]:
                common &= adj[landmark] # keep adjacent landmarks
                
            # gives landmarks connected to the landmarks in current simplex
            candidates = common.nonzero().flatten() 
            
            for landmark in candidates:
                # tensor --> integer
                landmark = landmark.item()
                
                # prevent duplicates of same simplex 
                # add stuff in increasing order
                if landmark > sim[-1]: 
                    new_sim = sim + (landmark,)
                    next_sims.append(new_sim)
                    
                    # pairwise edges
                    #Hmmmmmm TODO
                    filt = max(edge_filt[i, j].item() for i,j in combinations(new_sim,2))
                    st.append((new_sim, filt))
                
        current_sims = next_sims            
        dim += 1
        filt += 1
                            
    return st         



                
## FUZZY WITNESS #############################################################################################################################
##############################################################################################################################################  
def witness_rips(x, y, z, name, n_landmarks, max_dim, eps):
    """
    Inputs:  x, y, z......(List, List, List) 3d mapping
             name.........(String) title for figures
             n_landmarks..(int) number of landmarks (equispaced in time)
             max_dim......(int) max simplex dimension
             eps..........(float) landmark-witness radius
    Outputs: dim..........(Int) Dimension of simplex tree
             vertices.....(Int) Vertices in simplex tree
             simplices....(Int) Simplices in simplex tree
             betti........(List) Betti numbers of simplex tree
             plot.........(Figures) persistence diagram and plot of complex
    """
    # Formatting data
    points = np.vstack([x,y,z]).T
    N = len(points)
    
    print("landmarks and witnesses")
    # distances --> arc lengths
    dx = np.diff(points, axis = 0)
    lens = np.linalg.norm(dx, axis = 1)
    arc_len = np.concatenate([[0], np.cumsum(lens)])
    
    # arc_len[-1] = total arc length
    targets = np.linspace(0, arc_len[-1], n_landmarks)
    
    # points whose traveled distance is closest to equispaced
    landmark_is = np.searchsorted(arc_len, targets)
    
    # die, floating point errors
    landmark_is = np.clip(landmark_is, 0, N-1) 
    landmarks = points[landmark_is]
    mask = np.ones(N, dtype=bool)
    mask[landmark_is] = False
    witnesses = points[mask]
        
    print("Making simplex tree")
    st = simplex_tree_rips(landmarks, witnesses, max_dim, eps)

    
    simplex_tree = gd.SimplexTree()
    
    print("Inserting simplices")
    for simplex, filt in st:
        simplex_tree.insert(simplex, filtration = filt)
    
    # Persistent Homology
    print("Plotting")
    bar_codes = simplex_tree.persistence()
    
    fig = plt.figure(figsize = (6,6))
    gd.plot_persistence_diagram(bar_codes, inf_delta = 0.5) ### why not up to defined epsilon?? 
    plt.savefig(f"Witness_Persistence_{name}.png")
    plt.close(fig) 
    
    plotComplex(witnesses, landmarks, simplex_tree, name, 2, x, y, z)
    
    return (simplex_tree,
            simplex_tree.dimension(),
            simplex_tree.num_vertices(),
            simplex_tree.num_simplices(),
            simplex_tree.betti_numbers(), # TODO Check [0, 1, 2]?
            landmarks)
    