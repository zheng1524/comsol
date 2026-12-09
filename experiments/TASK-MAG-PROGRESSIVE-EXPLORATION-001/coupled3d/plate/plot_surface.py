"""Plot COMSOL solution samples in reference coordinates on the quarter plate."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as tri
import numpy as np


def main():
    p=argparse.ArgumentParser()
    p.add_argument("csv",type=Path)
    p.add_argument("png",type=Path)
    a=p.parse_args()
    data=np.loadtxt(a.csv,delimiter=",",skiprows=1)
    xy=np.round(data[:,:2],8)
    nodes,index=np.unique(xy,axis=0,return_inverse=True)
    mesh=tri.Triangulation(nodes[:,1],nodes[:,0])
    fig,axes=plt.subplots(2,1,figsize=(8.0,5.7),layout="constrained")
    for ax,column,title,unit in zip(axes,(3,4),("Vertical plate displacement","Magnetic flux density in plate"),
                                    ("mm","T")):
        values=np.bincount(index,weights=data[:,column])/np.bincount(index)
        result=ax.tripcolor(mesh,values,shading="gouraud",cmap="viridis")
        ax.set_aspect("equal",adjustable="box")
        ax.set(xlabel="Longitudinal material coordinate Y (mm)",ylabel="X (mm)",title=title)
        fig.colorbar(result,ax=ax,label=unit,shrink=0.8)
    fig.suptitle("Reference top face of the solved quarter plate | thickness 1 mm, gap 5 mm")
    fig.savefig(a.png,dpi=160)
    plt.close(fig)


if __name__=="__main__":
    main()
