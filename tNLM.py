
"--------------------------------TEMPORAL NON-LOCAL MEANS FILTER(tNLM)-------------------------------"

import os

import matplotlib.pyplot as plt
import numpy as np
import nibabel as nib

from sklearn.neighbors import NearestNeighbors

"---------------------------------------------FUNCTIONS--------------------------------------------"

def read(path):
    """ Returns list of subjects"""
    subjects = []
    for root, dirs, files in os.walk(path):
        for folder in dirs:
            if 'sub' in folder:
                subjects.append(folder)
    return subjects


def vertices(X, Y, Z):
    """ Returns list of vertices"""
    vertices = []
    for i, j, k in zip (X,Y,Z):
        vertices.append([i,j,k])
    vertices = np.array(vertices)
    return vertices


def weights(vols,s,r,h): 
    """ Returns weight for s & r """
    print('Calculating weights..')
    ws = vols[:, s[0], s[1],s[2]] # Vector representing the time-series at vertex s (source vertex).
    wr = vols[:, r[0], r[1],r[2]] # Vector representing the time-series at vertex r (r every neighbor of s)
    # Pearson's correlation returns [2,2] matrix: [Corr( X, X ), Corr( X, Y ),Corr( Y, X ),Corr( Y, Y )]
    np.seterr(divide='ignore', invalid='ignore')
    return np.exp(-(2-2*np.corrcoef(ws, wr))/h**2)


def data(vols, r, t=None):
    """ Return data from r at time = t """
    f= vols[t, r[0], r[1], r[2]]
    return f


def tnlm(vols, s, t, NEIGHS, WEIGHTS):
    """ Temporal Non-Local Means """
    n = NEIGHS[str(s[0])+str(s[1])+str(s[2])]
    w_sr = np.array([WEIGHTS[str(s[0])+str(s[1])+str(s[2])+"-"+str(r[0])+str(r[1])+str(r[2])] for r in n])
    d_rt = np.array([data(vols, r, t) for r in n]) # drt: for every neighbor r inside n (adjacency region of s)

    val = (1/np.sum(w_sr))*np.sum([d_rt[i]*w_sr[i] for i in range(len(n))]) # Value of filtered pixel
    #print(val)
    return val


def run(volumes, X, Y, Z, NEIGHS, WEIGHTS, V):
    """ Return processed images. """
    results = np.zeros_like(volumes).astype(np.float)
    #results[:, :, :, :] = volumes[:, :, :, :] #nose si cojer este results o el de abajo ya normalizado????
    # Get data to zero mean and unit variance
    vols = (volumes-np.mean(volumes, axis=(0,1,2)))/np.std(volumes, axis=(0,1,2))
    results[:, :, :, :] = vols[:, :, :, :]
    for t, vol in enumerate(vols):
        for i, j, k in zip(X, Y, Z):
            results[t, i, j, k] = tnlm(vols, [i,j,k], t, NEIGHS, WEIGHTS) # Apply tNLM filter to original images
        print("Volume", t+1, "out of", V, "completed")
    return results


 def visualization_vol_4D(vols, num_vol):
     """ Plotting different slices of a 4D volume """
     fig, ax = plt.subplots(1, 8, figsize=[18, 3])
     volume = vols[:, :, :, num_vol]  # first volume(example)
     s = 0
     slice = 0
     for _ in range(8):
         ax[s].imshow(volume[:, :, slice], 'gray')
         ax[s].set_xticks([])
         ax[s].set_yticks([])
         ax[s].set_title('Slice number: {}'.format(slice), color='r')
         s += 1
         slice += 5

     fig.subplots_adjust(wspace=0, hspace=0)
     plt.show()


 def visualization_vol_3D(vol):
     """ Plotting different slices of a 3D volume """
     fig, ax = plt.subplots(1, 8, figsize=[18, 3])
     s = 0
     slice = 0
     for _ in range(8):
         ax[s].imshow(vol[:, :, slice], 'gray')
         ax[s].set_xticks([])
         ax[s].set_yticks([])
         ax[s].set_title('Slice number: {}'.format(slice), color='r')
         s += 1
         slice += 5

     fig.subplots_adjust(wspace=0, hspace=0)
     plt.show()




"--------------------------------------------DATA PATH-------------------------------------------"

mainDir='XXX'

"-----------------------------------------READING SUBJECTS----------------------------------------"

subjects = read('/XXX/subjects')
#print(subjects)
for subj in subjects:
    Rest = os.path.join(mainDir+'/au'+subj+'_task-rest_bold.nii')
    GreyMatter=os.path.join(mainDir+'/c1meanu'+subj+'_task-rest_bold.nii')


    "-----------------------------------READING FUNCTIONAL DATA-------------------------------------"

    "UNSMOOTHED"
    UnsmoothedRest = nib.load(Rest, mmap=False)
    nifti_affine=UnsmoothedRest.affine.shape
    rest_vols = UnsmoothedRest.get_data()
    print('SHAPE_FunctionalData:', rest_vols.shape)
    print(UnsmoothedRest)

    "---------------------------------SEGMENTATION (GREY/WHITE/CSF)----------------------------------"

    "GREY MATTER"
    GreyImg = nib.load(GreyMatter, mmap=False)
    grey_matter = GreyImg.get_data()
    print('SHAPE_FunctionalGrayMatter:', grey_matter.shape)

    "------------------------------------VISUALIZATION OF DATA----------------------------------------"

    "Functional Data"
    Rest_Vol =visualization_vol_4D(rest_vols,num_vol=0)

    "Grey Matter"
    Grey_Matter_Vol = visualization_vol_3D(grey_matter)

    "------------------------------------------VARIABLES-----------------------------------------------"

    D=70 #number of neighbours to take for each source vertex
    H=0.7 #filter level
    V=120 #volumes

    "-----------------------------Extract pixels of interest (Non black pixels)------------------------"

    indices= np.where(grey_matter != [0])
    X= indices[0]; Y= indices[1]; Z= indices[2]
    print('X:',X,'lenX:', len(indices[0]),'Y:',Y,'lenY:', len(indices[1]),'Z:',Z,'lenZ:', len(indices[2]))
    grey_vertices = vertices(X, Y, Z)

    "--------------------------------------------FIND NEIGHBORS------------------------------------------"

    nbrs = NearestNeighbors(n_neighbors=D, algorithm='ball_tree').fit(grey_vertices)
    distances, indices = nbrs.kneighbors(grey_vertices)
    #print(indices)

    NEIGHS = {} #diccionario de los vecinos para cada source vertex de entrada.
    for p in indices:
        n = (grey_vertices[p])[0] #Nomenclatura del diccionario
        NEIGHS[str(n[0])+str(n[1])+str(n[2])]= grey_vertices[p]
        #print(NEIGHS)

    "--------------------------------------------3D Volumes to filter--------------------------------------"

    test_vols= rest_vols[:,:,:,:V]
    test_vols = np.rollaxis(test_vols,3)
    print('SHAPE_test_vols',test_vols.shape)

    "--------------------------------------------------WEIGHTS-----------------------------------------------"

    WEIGHTS = {} # dictionary for the weights of all the timeseries of K volumes chosen.
    # Calculate weights efficiently
    # key = pointA-pointB :: == example: "12-34" #key for the weight of each s (source vertex)
    # with each r (neighbour of s).
    for i, j, k in zip(X, Y, Z):
        vecino = NEIGHS[str(i)+str(j)+str(k)]
        for v in vecino:
            WEIGHTS[str(i)+str(j)+str(k)+"-"+str(v[0])+str(v[1])+str(v[2])] = weights(test_vols, [i,j,k], v, h=H)[0,1]
            #print(WEIGHTS)
    print("weights calculated")

    "----------------------------------------------APPLYING tNLM FILTER------------------------------------------"

    volume_processed = run(test_vols, X, Y, Z, NEIGHS, WEIGHTS,V)
    print("VOLUME_PROCESSED")

    "-------------------------------------------------SAVE THE RESULTS--------------------------------------------"

    path_results= mainDir+'/Results_tNLM'
    os.mkdir(path_results)
    volume_processed= np.rollaxis(volume_processed,0,4)
    print(volume_processed.shape)

    new_header = header = UnsmoothedRest.header.copy()
    new_affine = affine = UnsmoothedRest.affine.copy()
    vol_tNLM_filtered =nib.Nifti1Image(volume_processed, header=new_header, affine=new_affine)
    nib.save(vol_tNLM_filtered, os.path.join(path_results,'tNLM_'+subj+'._70_nii'))

    "-----------------------------------------------VISUALIZATION OF RESULTS---------------------------------------"

    "UNSMOOTHED"
    Rest_Vol =visualization_vol_4D(rest_vols, 0)

    "MASK UNSMOOTHED"
    Grey_Matter_Vol = visualization_vol_3D(grey_matter)

    "tNLM_SMOOTHED"
    Vol_Processed =visualization_vol_4D(vol_tNLM_filtered, 0)
