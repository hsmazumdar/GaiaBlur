
import math, itertools
from astropy.coordinates import SkyCoord
import astropy.units as u
old = {"CAL_PLANE":(30,0),"CAL_EXTINCT":(80,1),"CAL_LOWDENS":(150,20),"TEST_PLANE_1":(290,0),"TEST_PLANE_2":(330,0),"TEST_EXTINCT_1":(110,2),"TEST_EXTINCT_2":(207,-16),"TEST_LOWDENS_1":(240,-20),"TEST_LOWDENS_2":(60,25)}
new = {"NEW_PLANE_1":(310,0),"NEW_PLANE_2":(350,0),"NEW_EXTINCT_1":(174,-14),"NEW_EXTINCT_2":(353,17),"NEW_LOWDENS_1":(180,30),"NEW_LOWDENS_2":(300,-30)}
def sep(a,b):
    return SkyCoord(l=a[0]*u.deg,b=a[1]*u.deg,frame="galactic").separation(SkyCoord(l=b[0]*u.deg,b=b[1]*u.deg,frame="galactic")).deg
for n,c in new.items():
    s = sorted((sep(c,o),k) for k,o in old.items())[:2]
    s2 = sorted((sep(c,o),k) for k,o in new.items() if k!=n)[:1]
    ic = SkyCoord(l=c[0]*u.deg,b=c[1]*u.deg,frame="galactic").icrs
    print(n, c, "ra,dec", round(ic.ra.deg,3), round(ic.dec.deg,3), "nearest old:", [(round(x,2),k) for x,k in s], "nearest new:", [(round(x,2),k) for x,k in s2])

