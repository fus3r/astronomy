"""Solar gravity constants and two-body propagation used for the direction table."""
import numpy as np
SOLAR_MU = .0002959122082855911
AU = 149597870700.0

def propagate(x, v, days, beta, speed):
    """Elliptic Kepler f and g propagation. Initial velocity offset parallel to orbital velocity."""
    x = x[:,None,:]
    v = v[:,None,:]
    v = v + speed*86400/AU*v/np.linalg.norm(v, axis=2, keepdims=True)
    dot = (x*v).sum(axis=-1)
    r = np.linalg.norm(x, axis=2)
    mu = SOLAR_MU*(1-beta[None,:])
    a = (2/r - (v*v).sum(axis=-1)/mu)**-1
    assert (a > 0).all()
    m = days[:,None]*np.sqrt(mu/a**3)
    u = m.copy()
    for _ in range(12):
        h = dot/np.sqrt(mu*a)
        residual = u - (1-r/a)*np.sin(u) + h*(1-np.cos(u)) - m
        u -= residual/(1 - (1-r/a)*np.cos(u) + h*np.sin(u))
    assert np.max(np.abs(residual)) < 1e-12
    f = 1 - a/r*(1-np.cos(u))
    g = days[:,None] - np.sqrt(a**3/mu)*(u-np.sin(u))
    return x*f[:,:,None] + v*g[:,:,None]
