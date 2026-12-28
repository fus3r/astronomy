import numpy as np

def geom(jd,a,d,dist,angle):
 a,d=np.deg2rad([a,d])
 sky=np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)]])
 obs=jd+69.184/86400
 epoch=obs-dist/173.1446327
 r=np.deg2rad(angle)
 q=np.array([[np.sin(r),np.cos(r)],[np.cos(r),-np.sin(r)]])
 return epoch,sky,dist,q
