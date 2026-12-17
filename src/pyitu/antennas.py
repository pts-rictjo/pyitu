import numpy as np
from .tooling import c0

__desc__="""contains several ITU antenna definitions as functions with the same name code as the ITU document
def p465( freq , phi , D ) 
        - freq in GHz
        - phi in degrees
        - D in meters
        - bVerbose boolean prints more information if true
        - bLegacy uses model in use prior to 1993

        Recommendation ITU-R S.465-6
(01/2010)
Reference radiation pattern for earth station
antennas in the fixed-satellite service for
use in coordination and interference
assessment in the frequency range
from 2 to 31 GHz

NOTE 3 – For the purpose of determining the maximum permissible levels of interference in
Recommendations ITU-R S.466, ITU-R S.483, ITU-R S.523 and ITU-R S.735, receiving earthstation
antenna reference patterns no worse than stated in those Recommendations should apply


def f699( freq , phi , D , Gmax = None , GI = None, phi_r = None , phi_m = None , bF1245 = False ):
        - freq in GHz
        - phi in degrees
        - D in meters
        | Gmax maximum gain
        | GI gain of the first sidelobe
        | phi_r sidelobe position (non gain dependent)
        | phi_m sidelobe position (gain dependent shift)
        | bF1245 boolean sets calculation to corresponding ITU-F.1245 pattern for comparison
 
Recommendation ITU-R F.699-8
(01/2018; historical implementation)
Reference radiation patterns for fixed
wireless system antennas for use in
coordination studies and interference
assessment in the frequency range
from 100 MHz to 86 GHz

phi_r is assumed to correspond to the off-axis angle of the peak of the first side-lobe and the phase at phi_r is assumed to be 1.5*pi
phi_m also corresponds to the off-axis angle of the first sidelobe


def ap8( freq , phi , D , bVerbose = False )
        - freq in GHz
        - phi in degrees
        - D in meters
        | bVerbose boolean prints extra information
         
Appendix 8 Earth station antenna pattern for GSO networks. Only
for maximum antenna gain greater than 9.3 dB.

    Name \t: APERR_001V01
    Type \t: Earth station, Receiving and Transmitting
    AP8  \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_001V01.pdf

Mode        Pattern id
Receiving   	33
Transmitting	76


def ap30B( freq , phi , D ,
	  bVerbose = False , antenna_efficiency = 0.7 ) :
    if not np.isfinite(freq) or freq <= 0 or not np.isfinite(D) or D <= 0:
        raise ValueError("Require positive finite frequency and dish diameter")
    if not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require 0 <= off-axis angle <= 180 degrees")
    if not np.isfinite(antenna_efficiency) or not 0 < antenna_efficiency <= 1:
        raise ValueError("Antenna efficiency must be in (0, 1]")
    #
    desc_ = Appendix 30B reference Earth station antenna pattern.
Recommendation ITU-R S.580-6 reference Earth station antenna pattern.

    Name \t: APEREC015V01
    Type \t: Earth station, Receiving and Transmitting
    S580 \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APEREC015V01.pdf

Appendix 30B Earth station antenna pattern since WRC-03 applicable for D/lambda > 50.
Pattern is extended for D/lambda < 50 as in Appendix 8.
Pattern is extended for angles greater than 20 degrees as in Recommendation ITU-R S.465-5.
Pattern is extended in the main-lobe range as in Appendix 7 to produce continuous curves.
BR software sets antenna efficiency to 0.7 for technical examination.

Receiving    \t 605
Transmitting \t	606


def ap30Baeq29( freq , phi , D , coefA = 29 ,
		bVerbose = False , antenna_efficiency = 0.7 ) :
    if not np.isfinite(freq) or freq <= 0 or not np.isfinite(D) or D <= 0:
        raise ValueError("Require positive finite frequency and dish diameter")
    if not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require 0 <= off-axis angle <= 180 degrees")
    if not np.isfinite(antenna_efficiency) or not 0 < antenna_efficiency <= 1:
        raise ValueError("Antenna efficiency must be in (0, 1]")
		- freq in GHz
        - phi in degrees
        - D in meters
        | bVerbose boolean prints extra information
        | antenna_efficiency = 0.7
    
    Appendix 30B reference Earth station pattern with the improved side-lobe for coefficient A = 29.

    Name \t: APERR_002V01
    Type \t: Earth station, Receiving and Transmitting
    AP30B A = 29  \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_002V01.pdf

Receiving   	30, 31
Transmitting	73, 74
"""

def help() :
    print(__desc__)

def ap8( freq , phi , D , bVerbose = False ) :
    if not np.isfinite(freq) or freq <= 0 or not np.isfinite(D) or D <= 0:
        raise ValueError("Require positive finite frequency and dish diameter")
    if not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require 0 <= off-axis angle <= 180 degrees")
    #
    # AP8 : https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_001V01.pdf
    #
    desc_ = """Appendix 8 Earth station antenna pattern for GSO networks. Only
for maximum antenna gain greater than 9.3 dB.

    Name \t: APERR_001V01
    Type \t: Earth station, Receiving and Transmitting
    AP8  \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_001V01.pdf
    """
    if bVerbose :
        print ( desc_ )
    #
    # CONSTANTS
    # lambda is a reserved word in python so we use k for wavelength (not wavenumber)
    k     = c0/(freq*10**9)
    kD    = k / D
    Dk    = 1 / kD
    bCase = Dk >= 100

    Gmax  = 20 * np.log10(Dk) + 7.7
    if Gmax <= 9.3:
        raise ValueError("AP8 is specified only for maximum gain greater than 9.3 dBi")
    G1    = 2 + 15 * np.log10(Dk)
    phi_m = 20 * kD * np.sqrt(Gmax-G1)
    phi_b = 48
    phi_r = 15.85*kD**0.6 if bCase else 100*kD


    if phi_b < phi_r:
        raise ValueError("Unsupported AP8 geometry: phi_r exceeds phi_b")

    constants = {True:tuple((32,0,-10)),False:tuple((52,-10,10))}[bCase]

    phicase = 1*int(phi < phi_m) + 2*int(phi >= phi_m and phi < phi_r) + 3*int(phi_r <= phi and phi < phi_b) + 4*int(phi_b<=phi)

    match  phicase :
        case 1:
            G = Gmax - 2.5 * 10**(-3) * (Dk * phi)**2
        case 2:
            G = G1
        case 3:
            G = constants[0] + constants[1] * np.log10(Dk) - 25 * np.log10(phi)
        case 4:
            G = constants[2] + constants[1] * np.log10(Dk)
        case _ :
            print("ERROR: Bad case value")
    return (G)

def ap30B( freq , phi , D ,
	  bVerbose = False , antenna_efficiency = 0.7 ) :
    #
    desc_ = """Appendix 30B reference Earth station antenna pattern.
Recommendation ITU-R S.580-6 reference Earth station antenna pattern.

    Name \t: APEREC015V01
    Type \t: Earth station, Receiving and Transmitting
    S580 \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APEREC015V01.pdf

Appendix 30B Earth station antenna pattern since WRC-03 applicable for D/lambda > 50.
Pattern is extended for D/lambda < 50 as in Appendix 8.
Pattern is extended for angles greater than 20 degrees as in Recommendation ITU-R S.465-5.
Pattern is extended in the main-lobe range as in Appendix 7 to produce continuous curves.
BR software sets antenna efficiency to 0.7 for technical examination.

Receiving    \t 605
Transmitting \t	606
    """
    if bVerbose :
        print ( desc_ )
    #
    # CONSTANTS
    # lambda is a reserved word in python so we use k for wavelength (not wavenumber)
    k     = c0/(freq*10**9)
    kD    = k / D
    Dk    = 1 / kD
    bCase = Dk >= 50

    Gmax  = 10 * np.log10( Dk**2 * np.pi**2 * antenna_efficiency )
    G1    = 2 + 15 * np.log10( Dk ) if Dk<50 else -21 + 25 * np.log10(Dk) if Dk<100 else -1 + 15 * np.log10(Dk)

    phi_m = 20 * kD * np.sqrt( Gmax - G1 )
    phi_b = 10 ** ( 42/25 )
    phi_r = 15.85*kD**0.6 if Dk>=100 else 100*kD

    if Gmax < G1 :
        raise ValueError("Unsupported antenna geometry: peak gain is below the first-sidelobe level")
    if phi_b < phi_r : 
        print ("ERROR: Phib () is less than Phir ().")

    constants = {True:tuple((29,0,-10)),False:tuple((52,-10,10))}[bCase]

    phicase =	1*int(phi < phi_m) + 2*int(phi >= phi_m and phi < phi_r) +\
		3*int(phi_r <= phi and phi < phi_b) * int(not bCase) +\
                ( 3*int(phi_r <= phi and phi < 19.95) + 5*int(19.95 <= phi and phi < phi_b)  ) * int( bCase ) +\
		4*int(phi_b<=phi)

    match  phicase :
        case 1:
            G = Gmax - 2.5 * 10**(-3) * (Dk * phi)**2
        case 2:
            G = G1
        case 3:
            G = constants[0] + constants[1] * np.log10(Dk) - 25 * np.log10(phi)
        case 4:
            G = constants[2] + constants[1] * np.log10(Dk)
        case 5:
            G = np.min([ -3.5 , 32 - 25*np.log10(phi) ])
        case _ :
            print("ERROR: Bad case value")
    return (G)

def ap30Baeq29( freq , phi , D , coefA = 29 ,
		bVerbose = False , antenna_efficiency = 0.7 ) :
    #
    desc_ = """Appendix 30B reference Earth station pattern with the improved
side-lobe for coefficient A = 29.

    Name \t: APERR_002V01
    Type \t: Earth station, Receiving and Transmitting
    AP30B A = 29  \t: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_002V01.pdf

Appendix 30B Earth station antenna reference pattern applicable for D/lambda > 100. It is used for the determination of
coordination requirements and interference assessment in FSS Plan.

Pattern contains an optional improved near side-lobe (coefA=29) which may be used if so desired by administrations,
particularly in the cases where an aggregate C/I ratio of 26 dB cannot be obtained.

Pattern is extended for D/lambda < 100 as in Appendix 8.

Original Plan was based on the antennas having diameter 7 m for the 6/4 GHz band and 3 m for the 13/10-11 GHz band
and the antenna efficiency of 0.7.

WRC-03 replaced this Appendix 30B reference antenna pattern for coefA=32 by pattern APEREC015V01 (RR-2003). This
pattern (APERR_002V01) is still used as improved side-lobe Appendix 30B reference antenna pattern with coefA=29 for
D/lambda > 100.

BR software sets antenna efficiency to 0.7 for technical examination.
    """
    if bVerbose :
        print ( desc_ )
    #
    # CONSTANTS
    # lambda is a reserved word in python so we use k for wavelength (not wavenumber)
    k     = c0/(freq*10**9)
    kD    = k / D
    Dk    = 1 / kD
    bCase = Dk >= 100

    if coefA not in (29, 32):
        raise ValueError("coefA must be 29 or 32")
    if Dk > 100:
        coefA = 29

    Gmax  = 10 * np.log10( Dk**2 * np.pi**2 * antenna_efficiency )
    G1    = 15 * np.log10( Dk ) - 30 + coefA
    phi_m = 20 * kD * np.sqrt( Gmax - G1 )
    phi_b = 10 ** ( (coefA + 10)/25 )
    phi_r = 15.85*kD**0.6 if bCase else 100*kD

    if Gmax < G1:
        raise ValueError("Unsupported antenna geometry: Gmax is below G1")
    if phi_b < phi_r:
        raise ValueError("Unsupported antenna geometry: phi_r exceeds phi_b")

    constants = {True:tuple((0,0,-10)),False:tuple((20,-10,10))}[bCase]

    phicase = 1*int(phi < phi_m) + 2*int(phi >= phi_m and phi < phi_r) + 3*int(phi_r <= phi and phi < phi_b) + 4*int(phi_b<=phi)

    match  phicase :
        case 1:
            G = Gmax - 2.5 * 10**(-3) * (Dk * phi)**2
        case 2:
            G = G1
        case 3:
            G = coefA + constants[0] + constants[1] * np.log10(Dk) - 25 * np.log10(phi)
        case 4:
            G = constants[2] + constants[1] * np.log10(Dk)
        case _ :
            print("ERROR: Bad case value")
    return (G)


def f699( freq , phi , D , Gmax = None , GI = None, phi_r = None , phi_m = None , bF1245 = False ):
    """Historical F.699-8 (2018) reference pattern; not F.699-9 (2026)."""
    if not np.isfinite(freq) or not 0.1 <= freq <= 86:
        raise ValueError("This F.699-8 implementation is limited to 0.1-86 GHz")
    if not np.isfinite(D) or D <= 0 or not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require D > 0 and off-axis angle 0 <= phi <= 180 degrees")
    k = c0/(freq*10**9)

    if GI is None :
        # Implements ITU-R F.1245 / F.699 Note
        GI = 2 + 15*np.log10(D/k)
    if Gmax is None :
        # Implements ITU-R F.1245 / F.699 NOTE
        Gmax = 20.0*np.log10(D/k) + 7.7

    factor = 12.02 if bF1245 else 15.85
    if phi_r is None:
        phi_r = factor * (k/D)**0.6
    if phi_m is None:
        if Gmax < GI:
            raise ValueError("Gmax must be >= GI to calculate phi_m")
        phi_m = 20*(k/D) * np.sqrt(Gmax-GI)

    if not np.isfinite(Gmax) or not np.isfinite(GI) or not np.isfinite(phi_r) or not np.isfinite(phi_m):
        raise ValueError("Antenna pattern parameters must be finite")
    if Gmax < GI or phi_r < 0 or phi_m < 0:
        raise ValueError("Require Gmax >= GI and non-negative phi_r / phi_m")
    bLow = freq>=1 and freq<=70

    if D/k > 100 :
        phic = {True:48,False:120}
        constants = { tuple((True,True))  : [29,-13] , tuple((False,True)) : [29,-23] ,
                      tuple((True,False)) : [32,-10] , tuple((False,False)): [32,-20] }

        if phi == 0:
            G = Gmax
        elif phi < phi_m:
            G = Gmax - 2.5*10**(-3) * (D/k * phi)**2
        if phi >= phi_m and phi < np.max([phi_m,phi_r]) :
            G = GI
        if np.max([phi_m,phi_r]) <= phi  and phi < phic[bLow] :
            G = constants[tuple((bLow,bF1245))][0] - 25 * np.log10(phi)
        if phi >= phic[bLow] and phi <= 180 :
            G = constants[tuple((bLow,bF1245))][1]

    if D/k<=100 :
        phic = {True:48,False:120}
        constants = { tuple((True,True))  : [39,-3,0.5] , tuple((False,True)) : [39,-13,0.5] ,
                      tuple((True,False)) : [52,-10,1.0] , tuple((False,False)): [52,0,1.0] }

        phi_L = 100*k/D
        if phi == 0:
            G = Gmax
        elif phi < phi_m:
            G = Gmax - 2.5*10**(-3) * (D/k * phi)**2
        if phi >= phi_m and phi < phi_L :
            G = GI
        if phi_L <= phi  and phi < phic[bLow] :
            G = constants[tuple((bLow,bF1245))][0] - 25 * np.log10(phi) - 10 * np.log10(D/k) * constants[tuple((bLow,bF1245))][2]
        if phi >= phic[bLow] and phi <= 180 :
            G = constants[tuple((bLow,bF1245))][1] - 10 * np.log10(D/k) * constants[tuple((bLow,bF1245))][2]
    return G

def s465(freq , phi , D ,
          bVerbose = False , bLegacy = False) :
    return ( p465( freq , phi , D , bVerbose , bLegacy ) )

def p465( freq , phi , D ,
          bVerbose = False , bLegacy = False) :

    if not np.isfinite(freq) or not 2 <= freq <= 31:
        raise ValueError("S.465-6 reference pattern is defined for 2-31 GHz")
    if not np.isfinite(D) or D <= 0 or not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require D > 0 and off-axis angle 0 <= phi <= 180 degrees")
    k = c0/(freq*10**9)
    if bLegacy :
        if D/k > 100:
            raise ValueError("The S.465-6 legacy Note 4 pattern is limited to D/lambda <= 100")
        phimin = 100*k/D
        if phi < phimin:
            raise ValueError(f"S.465 sidelobe model is not defined below phi_min={phimin:g} degrees")
        return 52 - 10*np.log10(D/k) - 25*np.log10(phi) if phi < 48 else 10 - 10*np.log10(D/k)

    if D/k >= 50:
        phimin = max(1.0, 100*k/D)
    elif D/k < 33.3:
        # S.465-6 Note 5: use 2.5 degrees for receiving antennas below 33.3.
        phimin = 2.5
    else:
        phimin = max(2.0, 114*(k/D)**1.09)
    if bVerbose :
        print ( phimin , D/k )
    if phi < phimin:
        raise ValueError(f"S.465 sidelobe model is not defined below phi_min={phimin:g} degrees")
    if phi <= 48:
        return 32 - 25*np.log10(phi)  # phi_min <= phi <= 48 degrees
    return -10.0

def s672_4(Gmax, phi, psi0, Ls=-20):
    """ITU-R S.672-4 single-feed circular-beam pattern.

    ``psi0`` is the *half* 3-dB beamwidth in degrees, as defined in S.672-4.
    ``Ls`` is the near-in-sidelobe level relative to peak gain. S.672-4 gives
    -20, -25 and -30 dB; -10 dB is retained as the ITU Antenna Pattern
    Library's commonly used extension.
    """
    if Ls not in (-10, -20, -25, -30):
        raise ValueError("Ls must be one of -10, -20, -25 or -30 dB")
    if not np.isfinite(Gmax) or not np.isfinite(phi) or not np.isfinite(psi0):
        raise ValueError("Gmax, phi and psi0 must be finite")
    if psi0 <= 0 or not 0 <= phi <= 180:
        raise ValueError("Require psi0 > 0 and 0 <= phi <= 180 degrees")
    a = {-10: 1.83, -20: 2.58, -25: 2.88, -30: 3.16}[Ls]
    b = 6.32
    x = phi / psi0
    psi1 = psi0 * 10.0 ** ((Gmax + Ls + 20.0) / 25.0)
    if x <= a:
        gain = Gmax - 3.0*x**2
    elif x <= b:
        gain = Gmax + Ls
    elif phi <= psi1:
        gain = Gmax + Ls + 20.0 - 25.0*np.log10(x)
    else:
        gain = 0.0
    return max(0.0, float(gain))


def s672(Gmax, phi, phi0, Ls=-20):
    """Backward-compatible S.672 wrapper where ``phi0`` is full 3-dB width.

    New code should use :func:`s672_4` and pass the half-power beamwidth
    ``psi0`` explicitly, matching the terminology in Recommendation S.672-4.
    """
    return s672_4(Gmax, phi, phi0/2.0, Ls)


def s1528( Gmax , phi ):
    """Legacy S.1528-0 (2001) pattern; superseded by S.1528-1 (2026)."""
    if not np.isfinite(Gmax) or not np.isfinite(phi) or not 0 <= phi <= 180:
        raise ValueError("Require finite Gmax and 0 <= phi <= 180 degrees")
    desc_ = """ Recommendation ITU-R S.1528-0 space station antenna pattern for
non-GSO satellites operating in FSS below 30 GHz. Recommends 1.2

    Name \t: APSREC409V01
    Type \t: Space station, Receiving and Transmitting
    S1528\t:  https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/REC-1528.pdf

    https://www.itu.int/dms_pubrec/itu-r/rec/s/R-REC-S.1528-0-200106-I!!PDF-E.pdf
    """
    Ln = -15.0  # dB
    z	= 1

    a	= 2.58
    b	= 6.32
    Dk		= 10**( (Gmax-7.7)/20 )
    psib	= np.sqrt(1200) * Dk
    Y		= b*psib*10**( 0.04*(Gmax-15) )

    G1,G2,G3,G4,G5 = 0,0,0,0,0
    if phi == 0:
        G1 = Gmax
    elif phi <= a*psib :
        G1 = Gmax - 3 * (phi/psib)**1.5
    elif phi <= b * psib :
        G2 = Gmax - 15
    elif  phi <= Y :
        G3 = Gmax - 15 - 25 * np.log10 (phi/b/psib)
    elif phi <= 90 :
        G4 = 0
    elif phi<=180 :
        G5 = 0.25 * Gmax
    G = np.max([G1, G2, G3, G4, G5])
    return ( G )


if __name__=='__main__':

    print("ANTENNAS")
    help()
    print ( p465( freq=2 , phi=15 , D=1.0 , bVerbose=True ) )


# Explicit versioned aliases for reproducibility.
f699_8 = f699
s1528_0 = s1528


def f699_9(freq, phi, D, Gmax=None):
    """ITU-R F.699-9 (02/2026) reference pattern for FWS antennas.

    Parameters
    ----------
    freq : float or array_like
        Frequency in GHz. This implementation covers 1 to 174.8 GHz.
    phi : float or array_like
        Off-axis angle in degrees, 0 to 180.
    D : float
        Antenna diameter in metres.
    Gmax : float, optional
        Peak gain in dBi. If omitted, estimated as 20 log10(D/lambda) + 7.7.

    The function implements recommends 2.1/2.2 (D/lambda >100 and <=100)
    and 2.4 (86 to 174.8 GHz). It intentionally does not implement the
    separate 100 MHz to 1 GHz branch (recommends 2.3).
    """
    f = np.asarray(freq, dtype=float)
    p = np.asarray(phi, dtype=float)
    if np.any(~np.isfinite(f)) or np.any((f < 1.0) | (f > 174.8)):
        raise ValueError("F.699-9 implementation supports 1 to 174.8 GHz")
    if not np.isfinite(D) or D <= 0 or np.any(~np.isfinite(p)) or np.any((p < 0) | (p > 180)):
        raise ValueError("Require D > 0 and finite off-axis angles in [0, 180] degrees")
    f, p = np.broadcast_arrays(f, p)
    wavelength = c0 / (f * 1e9)
    x = D / wavelength
    gm = 20.0*np.log10(x) + 7.7 if Gmax is None else np.broadcast_to(np.asarray(Gmax, float), f.shape)
    if np.any(~np.isfinite(gm)):
        raise ValueError("Gmax must be finite")
    g1 = 2.0 + 15.0*np.log10(x)
    if np.any(gm < g1):
        raise ValueError("Peak gain must be at least the first sidelobe gain")
    phim = 20.0*np.sqrt(np.maximum(gm-g1, 0.0))/x
    phir = 15.85*x**(-0.6)
    high = f >= 70.0
    large = x > 100.0
    out = np.empty(f.shape, dtype=float)

    # Main beam and first sidelobe plateau.
    main = p < phim
    out[main] = (gm - 2.5e-3*(x*p)**2)[main]
    plateau = (~main) & (p < np.maximum(phim, phir)) & large
    out[plateau] = g1[plateau]

    # D/lambda > 100: constant reference sidelobe envelope.
    m = large & ~main & ~plateau
    lim = np.where(high, 120.0, 48.0)
    logpart = m & (p < lim)
    out[logpart] = (32.0 - 25.0*np.log10(np.maximum(p[logpart], 1e-300)))
    floor = m & ~logpart
    out[floor] = np.where(high[floor], -20.0, -10.0)

    # D/lambda <= 100: transition at 100 lambda/D, then scaled envelope.
    small = ~large
    theta1 = 100.0/x
    plateau2 = small & ~main & (p < theta1)
    out[plateau2] = g1[plateau2]
    log2 = small & ~main & ~plateau2 & (p < lim)
    out[log2] = (52.0 - 10.0*np.log10(x[log2]) - 25.0*np.log10(np.maximum(p[log2], 1e-300)))
    floor2 = small & ~main & ~plateau2 & ~log2
    out[floor2] = -10.0*np.log10(x[floor2])
    return float(out) if out.ndim == 0 else out


def s1528_1(freq, phi, Gmax, psi_b, LN=-20.0, *, beam_axis_ratio=1.0,
            far_sidelobe=0.0, back_lobe=None, allow_out_of_scope=False):
    """ITU-R S.1528-1 recommends 1.2 multiple-beam NGSO reference pattern.

    ``psi_b`` is the half-power beamwidth (half the 3-dB beamwidth) in
    degrees in the plane of interest. ``beam_axis_ratio`` is major/minor
    beam-axis ratio z (>=1). ``freq`` is accepted for API consistency and
    reserved for future wavelength-derived beamwidth helpers; this mask is
    angular once psi_b is supplied. Supports LN=-15,-20,-25,-30 dB.
    Frequencies >=30 GHz require the explicit ``allow_out_of_scope=True``
    switch; doing so is an extrapolation, not an extension of Recommendation
    scope, and must be recorded by the calling application.
    """
    if not np.isfinite(freq) or freq <= 0:
        raise ValueError("Frequency must be positive and finite")
    if freq >= 30 and not allow_out_of_scope:
        raise ValueError("S.1528-1 applies below 30 GHz; set allow_out_of_scope=True only for an explicitly documented extrapolation")
    if LN not in (-15, -20, -25, -30):
        raise ValueError("LN must be -15, -20, -25 or -30 dB")
    vals = (Gmax, psi_b, beam_axis_ratio, far_sidelobe)
    if any(not np.isfinite(v) for v in vals) or psi_b <= 0 or beam_axis_ratio < 1:
        raise ValueError("Require finite Gmax, psi_b, far_sidelobe and axis ratio >= 1")
    p = np.asarray(phi, dtype=float)
    if np.any(~np.isfinite(p)) or np.any((p < 0) | (p > 180)):
        raise ValueError("Off-axis angle must be in [0, 180] degrees")
    z = float(beam_axis_ratio)
    coeff = {-15: 1.4, -20: 1.0, -25: 0.6, -30: 0.4}[LN]
    radicand = 1.0-coeff*np.log10(z)
    if radicand <= 0:
        raise ValueError("beam_axis_ratio is outside the validity of the S.1528-1 a-coefficient")
    a = 2.58*np.sqrt(radicand)
    b = 6.32
    lb = max(15.0 + LN + 0.25*Gmax + 5.0*np.log10(z), 0.0) if back_lobe is None else float(back_lobe)
    if not np.isfinite(lb):
        raise ValueError("back_lobe must be finite")
    x = p/psi_b
    y = b*psi_b*10.0**(0.04*(Gmax+LN-far_sidelobe))
    out = np.empty_like(p, dtype=float)
    m1 = x <= a
    out[m1] = Gmax - 3.0*x[m1]**1.5
    m2 = (x > a) & (x <= 0.5*b)
    out[m2] = Gmax + LN + 20.0*np.log10(z)
    m3 = (x > 0.5*b) & (x <= b)
    out[m3] = Gmax + LN
    m4 = (x > b) & (p <= y)
    out[m4] = Gmax + LN + 25.0*np.log10(b*psi_b) - 25.0*np.log10(p[m4])
    m5 = (p > y) & (p <= 90.0)
    out[m5] = far_sidelobe
    m6 = p > 90.0
    out[m6] = lb
    return float(out) if out.ndim == 0 else out


def s1528_1_orbit_class(freq, phi, Gmax, psi_b, orbit_class="LEO", *, far_sidelobe=0.0,
                        allow_out_of_scope=False):
    """S.1528-1 recommends 1.3 simplified LEO/MEO pattern (D/lambda < 35).

    ``psi_b`` is half the 3-dB beamwidth in degrees. ``orbit_class`` is
    ``'LEO'`` or ``'MEO'``. The equations are the explicit simplified mask
    in recommends 1.3, not the multiple-beam mask in recommends 1.2.
    Frequencies >=30 GHz require ``allow_out_of_scope=True`` and must be
    reported by the calling application as an extrapolation.
    """
    if not np.isfinite(freq) or freq <= 0:
        raise ValueError("Frequency must be positive and finite")
    if freq >= 30 and not allow_out_of_scope:
        raise ValueError("S.1528-1 applies below 30 GHz; set allow_out_of_scope=True only for an explicitly documented extrapolation")
    if orbit_class.upper() not in ("LEO", "MEO"):
        raise ValueError("orbit_class must be 'LEO' or 'MEO'")
    if not np.isfinite(Gmax) or not np.isfinite(psi_b) or psi_b <= 0 or not np.isfinite(far_sidelobe):
        raise ValueError("Require finite Gmax, positive psi_b and finite far_sidelobe")
    p = np.asarray(phi, dtype=float)
    if np.any(~np.isfinite(p)) or np.any((p < 0) | (p > 180)):
        raise ValueError("Off-axis angle must be in [0, 180] degrees")
    leo = orbit_class.upper() == "LEO"
    ls = -6.75 if leo else -12.0
    y = (1.5 if leo else 2.0)*psi_b
    z = y*10.0**(0.04*(Gmax+ls-far_sidelobe))
    out = np.empty_like(p, dtype=float)
    main = p <= y
    out[main] = Gmax - 3.0*(p[main]/psi_b)**2
    side = (p > y) & (p <= z)
    out[side] = Gmax + ls - 25.0*np.log10(p[side]/y)
    out[~(main | side)] = far_sidelobe
    return float(out) if out.ndim == 0 else out



def _f1245_inputs(freq, phi, diameter, gmax):
    f = np.asarray(freq, dtype=float)
    p = np.asarray(phi, dtype=float)
    if np.any(~np.isfinite(f)) or np.any((f < 1.0) | (f > 86.0)):
        raise ValueError("F.1245-3 is defined for 1 to 86 GHz")
    if not np.isfinite(diameter) or diameter <= 0:
        raise ValueError("Antenna diameter must be positive and finite")
    if np.any(~np.isfinite(p)) or np.any((p < 0.0) | (p > 180.0)):
        raise ValueError("Off-axis angle must be finite and in [0, 180] degrees")
    f, p = np.broadcast_arrays(f, p)
    x = diameter * f * 1e9 / c0
    gm = 20.0 * np.log10(x) + 7.7 if gmax is None else np.broadcast_to(np.asarray(gmax, dtype=float), f.shape)
    if np.any(~np.isfinite(gm)):
        raise ValueError("Peak gain must be finite")
    g1 = 2.0 + 15.0 * np.log10(x)
    if np.any(gm < g1):
        raise ValueError("Peak gain must be at least the first sidelobe gain")
    phim = 20.0 / x * np.sqrt(np.maximum(gm - g1, 0.0))
    return f, p, x, gm, g1, phim


def f1245_3(freq, phi, D, Gmax=None, *, polarization_advantage=False):
    """ITU-R F.1245-3 (01/2019) average co-polar pattern for point-to-point FWS.

    Parameters use GHz, degrees and metres. ``Gmax`` is optional and defaults
    to the Recommendation's D/lambda relationship. This is the main-text
    average sidelobe model (recommends 2.1/2.2), intended for aggregate or
    time-varying interference cases. For the distinct Annex 1 generalized
    spatial-statistical pattern, use :func:`f1245_3_generalized`.

    The recommendation covers 1--86 GHz and rotationally symmetric antennas.
    Only co-polar gain is returned. ``polarization_advantage=True`` applies
    Note 7's -1.7 dB effective-gain adjustment strictly inside the 3-dB
    main-beam angle; it is an explicit modelling choice, not a default.
    """
    f, p, x, gm, g1, phim = _f1245_inputs(freq, phi, D, Gmax)
    high = f >= 70.0
    large = x > 100.0
    out = np.empty(f.shape, dtype=float)

    # D/lambda > 100: first-sidelobe plateau and average sidelobe envelope.
    m = large
    phir = 12.02 * x**(-0.6)
    plateau_end = np.maximum(phim, phir)
    main = m & (p < phim)
    plateau = m & ~main & (p < plateau_end)
    outer = m & ~main & ~plateau
    out[main] = (gm - 2.5e-3 * (x * p)**2)[main]
    out[plateau] = g1[plateau]
    limit = np.where(high, 120.0, 48.0)
    log_region = outer & (p < limit)
    floor_region = outer & ~log_region
    out[log_region] = 29.0 - 25.0*np.log10(p[log_region])
    out[floor_region] = np.where(high[floor_region], -23.0, -13.0)

    # D/lambda <= 100: energy-constrained average sidelobe model.
    small = ~large
    main_s = small & (p < phim)
    side_s = small & ~main_s
    out[main_s] = (gm - 2.5e-3 * (x * p)**2)[main_s]
    limit_s = np.where(high, 120.0, 48.0)
    log_s = side_s & (p < limit_s)
    floor_s = side_s & ~log_s
    out[log_s] = (39.0 - 5.0*np.log10(x) - 25.0*np.log10(np.maximum(p, 1e-300)))[log_s]
    out[floor_s] = np.where(high[floor_s], -13.0, -3.0) - 5.0*np.log10(x[floor_s])

    # At exact boresight, the limiting main-beam value is Gmax.
    out = np.where(p == 0.0, gm, out)
    if polarization_advantage:
        phi_3db = 35.0 / x
        apply = (p > 0.0) & (p < phi_3db)
        out = np.where(apply, out - 1.7, out)
    return float(out) if out.ndim == 0 else out


def f1245_3_generalized(freq, phi, D, Gmax=None):
    """ITU-R F.1245-3 Annex 1 generalized pattern for spatial statistics.

    This is distinct from the main-text average pattern. It models sinusoidal
    sidelobe variation around the average envelope and is provided for the
    Recommendation's provisional few-entry spatial-statistical application.
    Inputs use GHz, degrees and metres; output is co-polar gain in dBi.
    """
    f, p, x, gm, g1, _ = _f1245_inputs(freq, phi, D, Gmax)
    high = f >= 70.0
    large = x > 100.0
    out = np.empty(f.shape, dtype=float)

    # D/lambda > 100, Annex 1 equations (1)-(2).
    xr = 15.85 * x**(-0.6)
    fr = 10.0*np.log10(0.9*np.sin(np.pi*p/(2.0*xr))**2 + 0.1)
    ga = gm - 2.5e-3*(x*p)**2
    gb = g1 + fr
    inside = large & (p < xr)
    out[inside] = np.maximum(ga, gb)[inside]
    outer = large & ~inside
    lim = np.where(high, 120.0, 48.0)
    log_region = outer & (p < lim)
    floor_region = outer & ~log_region
    out[log_region] = (32.0 - 25.0*np.log10(np.maximum(p, 1e-300)) + fr)[log_region]
    out[floor_region] = (np.where(high, -20.0, -10.0) + fr)[floor_region]

    # D/lambda <= 100, Annex 1 equations (3)-(4).
    xr_s = 39.8 * x**(-0.8)
    fr_s = 10.0*np.log10(0.9*np.sin(np.pi*p/(2.0*xr_s))**2 + 0.1)
    ga_s = gm - 2.5e-3*(x*p)**2
    gb_s = g1 + fr_s
    inside_s = (~large) & (p < xr_s)
    out[inside_s] = np.maximum(ga_s, gb_s)[inside_s]
    outer_s = (~large) & ~inside_s
    lim_s = np.where(high, 120.0, 48.0)
    log_s = outer_s & (p < lim_s)
    floor_s = outer_s & ~log_s
    out[log_s] = (42.0 - 5.0*np.log10(x) - 25.0*np.log10(np.maximum(p, 1e-300)) + fr_s)[log_s]
    out[floor_s] = (np.where(high, -10.0, -5.0) - 5.0*np.log10(x) + fr_s)[floor_s]

    out = np.where(p == 0.0, gm, out)
    return float(out) if out.ndim == 0 else out
