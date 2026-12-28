import numpy as np
ARC=3600*180/np.pi
def mad(x):
 return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
def tangent(ra,dec,a,d):
 a0,d0,y=np.deg2rad(ra-a),np.deg2rad(d),np.deg2rad(dec)
 c=np.cos(y)
 norm=np.sin(d0)*np.sin(y)+np.cos(d0)*c*np.cos(a0)
 return np.column_stack([c*np.sin(a0),np.cos(d0)*np.sin(y)-np.sin(d0)*c*np.cos(a0)])*ARC/norm[:,None]
