## IMPORTS ###################################################################################################################################
##############################################################################################################################################
import torch
import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["text.usetex"] = False
import matplotlib.pyplot as plt
import gudhi as gd
import time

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

def makeDhat(D, landmarks, new_sims, R):
    """
    Makes Dhat as tensor, all ops on GPU
    Inputs:  D..............(CUDA tensor) distance if distance < R, otherwise -1.
             landmarks....(np array)
             new_sims.....(np array) list of simplices
             R............(float) max dist between landmarks
    Outputs: good.........(CUDA tensor) boolean TODO MAKE FILT VALUES
    """
    device = D.device
    L = torch.as_tensor(landmarks, dtype = D.dtype, device = device)
    simplices = torch.as_tensor(list(new_sims), dtype = torch.long, device = device)
    n_simplices = simplices.shape[0]
    n_witnesses = D.shape[1]
    
    # no new simplices check
    if n_simplices == 0:
        return torch.zeros((0, n_witnesses), dtype = torch.bool, device = device)

    
    land_dist = torch.cdist(L, L) # distances btwn landmarks
    simp_dist = D[simplices] # dists for each vertex of each simplex
    good_dist = simp_dist >= 0 # idxs of not -1 distances
    
    # get closest landmark 
    masked = simp_dist.masked_fill(~good_dist, float("inf"))
    closest, closest_idx = masked.min(dim = 1)
    closest_land = simplices.gather(1, closest_idx)
    
    # distance to closest landmark
    dist_to_l = land_dist[simplices[:, :, None], closest_land[:, None, :]]
    good = good_dist.any(dim=1) & (dist_to_l <= R).all(dim=1)
    
    return good
    
def fuzzy_simplex_tree_CUDA(landmarks, witnesses, max_dim = 3, eps = 0, R = 0):
    """
    Connects landmarks if they share a witness
    Inputs:  landmarks......(np array)
             witnesses......(np array)
             max_dim........(int) max simplex dimension
             eps............(float) radius for landmark-witness
             R..............(int) radius for landmark-landmark
    Outputs: st.............(simplex tree) [((landmark index), filtration)]
    """
    # TODO: more intelligent filtration
    dim = 1
    filt = 1
    st = [] 
    st = [((i,), 0) for i in range(len(landmarks))] 
    new_sims = []
    
    # CUDA TENSOR!
    D = make_distance_matrix(landmarks, witnesses, eps)    

    # Pairwise compare landmarks
    if max_dim >= 2:
        witnessed = (D >= 0).float() # do this in make D
        
        # symmetric, diag counts num witnesses/landmark
        shared = witnessed @ witnessed.T # expensive
        
        # keep only unique non-diag pairs of landmarks
        pair_mask = torch.triu(shared > 0, diagonal = 1) # boolean matrix, only need upper triangular part
        pairs = pair_mask.nonzero(as_tuple = False).cpu().tolist()    # gets indicies
        
        for i, j in pairs:
            new_sims.append((i, j))
            st.append(((i, j), filt))
                
        dim += 1
        filt += 1
        
    while dim <= max_dim:
        current_sims = new_sims
        Dhat = makeDhat(D, landmarks, new_sims, R) # Tell CUDA to deallocate for D
        Dhat = Dhat.float()
        shared = Dhat @ Dhat.T # expensive probably
        
        pairs = torch.triu(shared > 0, diagonal = 1).nonzero(as_tuple = False).cpu().tolist()
        
        next_sims = []
        seen_already = set()
        
        for i, j in pairs:
            union = tuple(sorted(set(current_sims[i]) | set(current_sims[j])))
            if len(union) - 1 == dim:
                seen_already.add(union)
                st.append((union, filt))
                next_sims.append(union)
                            
        # Increase dimension   
        new_sims = next_sims               
        dim += 1
        filt += 1
                            
    return st         



                
## FUZZY WITNESS #############################################################################################################################
##############################################################################################################################################  
def fuzzy_witness_complex_CUDA(x, y, z, name, n_landmarks, max_dim, eps, R):
    """
    Inputs:  x, y, z......(List, List, List) 3d mapping
             name.........(String) title for figures
             n_landmarks..(int) number of landmarks (equispaced in time)
             max_dim......(int) max simplex dimension
             eps..........(float) landmark-witness radius
             R............(float) landmark-landmark radius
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
    # Landmarks equispaced in time
    # chop into grid cells, if i dont have a lnadmark in there dont add another one
    # nonuniform spacing based on speed traveling same distance per point (delta x) delta t = deltax / speed fix delta x let delta t vary 
    landmark_is = np.linspace(0, N-1, n_landmarks, dtype = int)
    landmarks = points[landmark_is]
    mask = np.ones(N, dtype=bool)
    mask[landmark_is] = False
    witnesses = points[mask]
        
    print("Making simplex tree")
    st = fuzzy_simplex_tree_CUDA(landmarks, witnesses, max_dim, eps, R)

    
    simplex_tree = gd.SimplexTree()
    
    print("Inserting simplices")
    for simplex, filt in st:
        simplex_tree.insert(simplex, filtration = filt)
    
    # Persistent Homology
    print("Plotting")
    bar_codes = simplex_tree.persistence()
    
    fig = plt.figure(figsize = (6,6))
    gd.plot_persistence_diagram(bar_codes)
    plt.savefig(f"Witness_Persistence_{name}.png")
    plt.close(fig) 
    
    plotComplex(witnesses, landmarks, simplex_tree, name, 2, x, y, z)
    
    return (simplex_tree,
            simplex_tree.dimension(),
            simplex_tree.num_vertices(),
            simplex_tree.num_simplices(),
            simplex_tree.betti_numbers(),
            landmarks)
    