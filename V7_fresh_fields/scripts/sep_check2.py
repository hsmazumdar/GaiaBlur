
from astropy.coordinates import SkyCoord
import astropy.units as u
old = {"CAL_PLANE":(30,0),"CAL_EXTINCT":(80,1),"CAL_LOWDENS":(150,20),"TEST_PLANE_1":(290,0),"TEST_PLANE_2":(330,0),"TEST_EXTINCT_1":(110,2),"TEST_EXTINCT_2":(207,-16),"TEST_LOWDENS_1":(240,-20),"TEST_LOWDENS_2":(60,25)}
new = {"NEW_PLANE_1":(310,0),"NEW_PLANE_2":(350,0),"NEW_EXTINCT_1":(174,-14),"NEW_EXTINCT_2":(353,17),"NEW_LOWDENS_1":(180,30)}
def sep(a,b):
    return SkyCoord(l=a[0]*u.deg,b=a[1]*u.deg,frame="galactic").separation(SkyCoord(l=b[0]*u.deg,b=b[1]*u.deg,frame="galactic")).deg
for c in [(270,-30),(250,-40),(220,30),(100,-35),(320,30),(30,-30),(0,40),(340,-30),(200,-35),(150,-35),(120,35),(280,40),(45,40)]:
    ic = SkyCoord(l=c[0]*u.deg,b=c[1]*u.deg,frame="galactic").icrs
    so = min(sep(c,o) for o in old.values()); sn = min(sep(c,o) for o in new.values())
    print(c, "dec", round(ic.dec.deg,1), "min old", round(so,1), "min new", round(sn,1))

