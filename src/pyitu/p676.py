lic_ = """
   Copyright 2025 Richard Tjörnhammar

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
"""
import pandas as pd
import numpy as np
from .p835 import atmosphere_environment

default_env = atmosphere_environment( Z=0.1 )

__desc__ = """ Attenuation by atmospheric gases and related effects 
# Recommendation ITU-R P.676-13

def gasattenuation( freq , p=default_env[0] , e=default_env[1] , T=default_env[2]) :
    gamma = 0.1820 * freq * ( NbisO(freq,p,e,T) + NbisWater(freq,p,e,T) )    
    return ( gamma )

def NbisN(freq,p,e,T) :
    # ND( f ) is the dry continuum due to pressure-induced nitrogen absorption

def NbisO(freq,p,e,T, bNitrogen=True ) :
    # Oxygen vapour peaks
    # Include if bNitrogen the dry continuum due to pressure-induced nitrogen absorption > 
    #     ND( f ) or NbisN(freq,p,e,T)  

def NbisWater(freq,p,e,T) :
    # Water vapour peaks

def help()
    # Prints this message
"""

def help() :
    print(__desc__)

TABLE1 = """50.474214
0.975
9.651
6.690
0.0
2.566
6.850
50.987745
2.529
8.653
7.170
0.0
2.246
6.800
51.503360
6.193
7.709
7.640
0.0
1.947
6.729
52.021429
14.320
6.819
8.110
0.0
1.667
6.640
52.542418
31.240
5.983
8.580
0.0
1.388
6.526
53.066934
64.290
5.201
9.060
0.0
1.349
6.206
53.595775
124.600
4.474
9.550
0.0
2.227
5.085
54.130025
227.300
3.800
9.960
0.0
3.170
3.750
54.671180
389.700
3.182
10.370
0.0
3.558
2.654
55.221384
627.100
2.618
10.890
0.0
2.560
2.952
55.783815
945.300
2.109
11.340
0.0
–1.172
6.135
56.264774
543.400
0.014
17.030
0.0
3.525
–0.978
56.363399
1331.800
1.654
11.890
0.0
–2.378
6.547
56.968211
1746.600
1.255
12.230
0.0
–3.545
6.451
57.612486
2120.100
0.910
12.620
0.0
–5.416
6.056
58.323877
2363.700
0.621
12.950
0.0
–1.932
0.436
58.446588
1442.100
0.083
14.910
0.0
6.768
–1.273
59.164204
2379.900
0.387
13.530
0.0
–6.561
2.309
59.590983
2090.700
0.207
14.080
0.0
6.957
–0.776
60.306056
2103.400
0.207
14.150
0.0
–6.395
0.699
60.434778
2438.000
0.386
13.390
0.0
6.342
–2.825
61.150562
2479.500
0.621
12.920
0.0
1.014
–0.584
61.800158
2275.900
0.910
12.630
0.0
5.014
–6.619
62.411220
1915.400
1.255
12.170
0.0
3.029
–6.759
62.486253
1503.000
0.083
15.130
0.0
–4.499
0.844
62.997984
1490.200
1.654
11.740
0.0
1.856
–6.675
63.568526
1078.000
2.108
11.340
0.0
0.658
–6.139
64.127775
728.700
2.617
10.880
0.0
–3.036
–2.895
64.678910
461.300
3.181
10.380
0.0
–3.968
–2.590
65.224078
274.000
3.800
9.960
0.0
–3.528
–3.680
65.764779
153.000
4.473
9.550
0.0
–2.548
–5.002
66.302096
80.400
5.200
9.060
0.0
–1.660
–6.091
66.836834
39.800
5.982
8.580
0.0
–1.680
–6.393
67.369601
18.560
6.818
8.110
0.0
–1.956
–6.475
67.900868
8.172
7.708
7.640
0.0
–2.216
–6.545
68.431006
3.397
8.652
7.170
0.0
–2.492
–6.600
68.960312
1.334
9.650
6.690
0.0
–2.773
-6.650
118.750334
940.300
0.010
16.640
0.0
-0.439
0.079
368.498246
67.400
0.048
16.400
0.0
0.000
0.000
424.763020
637.700
0.044
16.400
0.0
0.000
0.000
487.249273
237.400
0.049
16.000
0.0
0.000
0.000
715.392902
98.100
0.145
16.000
0.0
0.000
0.000
773.839490
572.300
0.141
16.200
0.0
0.000
0.000
834.145546
183.100
0.145
14.700
0.0
0.000
0.000""".replace("–","-")

TABLE2="""22.235080
.1079
2.144
26.38
.76
5.087
1.00
67.803960
.0011
8.732
28.58
.69
4.930
.82
119.995940
.0007
8.353
29.48
.70
4.780
.79
183.310087
2.273
.668
29.06
.77
5.022
.85
321.225630
.0470
6.179
24.04
.67
4.398
.54
325.152888
1.514
1.541
28.23
.64
4.893
.74
336.227764
.0010
9.825
26.93
.69
4.740
.61
380.197353
11.67
1.048
28.11
.54
5.063
.89
390.134508
.0045
7.347
21.52
.63
4.810
.55
437.346667
.0632
5.048
18.45
.60
4.230
.48
439.150807
.9098
3.595
20.07
.63
4.483
.52
443.018343
.1920
5.048
15.55
.60
5.083
.50
448.001085
10.41
1.405
25.64
.66
5.028
.67
470.888999
.3254
3.597
21.34
.66
4.506
.65
474.689092
1.260
2.379
23.20
.65
4.804
.64
488.490108
.2529
2.852
25.86
.69
5.201
.72
503.568532
.0372
6.731
16.12
.61
3.980
.43
504.482692
.0124
6.731
16.12
.61
4.010
.45
547.676440
.9785
.158
26.00
.70
4.500
1.00
552.020960
.1840
.158
26.00
.70
4.500
1.00
556.935985
497.0
.159
30.86
.69
4.552
1.00
620.700807
5.015
2.391
24.38
.71
4.856
.68
645.766085
.0067
8.633
18.00
.60
4.000
.50
658.005280
.2732
7.816
32.10
.69
4.140
1.00
752.033113
243.4
.396
30.86
.68
4.352
.84
841.051732
.0134
8.177
15.90
.33
5.760
.45
859.965698
.1325
8.055
30.60
.68
4.090
.84
899.303175
.0547
7.914
29.85
.68
4.530
.90
902.611085
.0386
8.429
28.65
.70
5.100
.95
906.205957
.1836
5.110
24.08
.70
4.700
.53
916.171582
8.400
1.441
26.73
.70
5.150
.78
923.112692
.0079
10.293
29.00
.70
5.000
.80
970.315022
9.009
1.919
25.50
.64
4.940
.67
987.926764
134.6
.257
29.85
.68
4.550
.90
1780.0
17506.
.952
196.3
2.00
24.15
5.00""".replace("–","-")

table1_df = pd.DataFrame(np.array([float(f) if len(f)>0 else 0 for f in TABLE1.split('\n')]).reshape(-1,7), columns=["f0","a1","a2","a3","a4","a5","a6"] )
table2_df = pd.DataFrame(np.array([float(f) if len(f)>0 else 0 for f in TABLE2.split('\n')]).reshape(-1,7), columns=["f0","b1","b2","b3","b4","b5","b6"] )

def _columns(data, names):
    """Extract table columns as plain NumPy arrays (pandas is not needed in kernels)."""
    return [np.asarray(data[name], dtype=float) for name in names]


def linestrength_S(type="oxygen", p=1.0, e=1.0, T=300.0,
                   data=None):
    """P.676-13 line strengths. p is dry pressure; e is vapour partial pressure."""
    if data is None:
        data = {"oxygen": table1_df, "water": table2_df}
    theta = 300.0 / np.asarray(T, dtype=float)
    if type == "oxygen":
        _, a1, a2, *_ = _columns(data[type], ("f0", "a1", "a2", "a3", "a4", "a5", "a6"))
        return a1 * 1e-7 * np.asarray(p)[..., None] * theta[..., None]**3 * np.exp(a2 * (1.0 - theta[..., None]))
    if type == "water":
        _, b1, b2, *_ = _columns(data[type], ("f0", "b1", "b2", "b3", "b4", "b5", "b6"))
        return b1 * 1e-1 * np.asarray(e)[..., None] * theta[..., None]**3.5 * np.exp(b2 * (1.0 - theta[..., None]))
    raise ValueError("type must be 'oxygen' or 'water'")


def lineshape_F(freq, type="oxygen", p=1.0, e=1.0, T=300.0, data=None):
    """P.676-13 line-shape factor, vectorized over frequency and atmosphere."""
    if data is None:
        data = {"oxygen": table1_df, "water": table2_df}
    f = np.asarray(freq, dtype=float)
    if np.any(~np.isfinite(f)) or np.any(f < 0):
        raise ValueError("Frequency must be finite and non-negative (GHz)")
    p, e, T, f = np.broadcast_arrays(np.asarray(p, float), np.asarray(e, float), np.asarray(T, float), f)
    theta = 300.0 / T
    if type == "oxygen":
        fi, _, _, a3, a4, a5, a6 = _columns(data[type], ("f0", "a1", "a2", "a3", "a4", "a5", "a6"))
        width = a3 * 1e-4 * (p[..., None] * theta[..., None]**(0.8-a4) + 1.1*e[..., None]*theta[..., None])
        width = np.sqrt(width**2 + 2.25e-6)
        delta = (a5 + a6*theta[..., None]) * 1e-4 * (p+e)[..., None] * theta[..., None]**0.8
    elif type == "water":
        fi, _, _, b3, b4, b5, b6 = _columns(data[type], ("f0", "b1", "b2", "b3", "b4", "b5", "b6"))
        width0 = b3 * 1e-4 * (p[..., None]*theta[..., None]**b4 + b5*e[..., None]*theta[..., None]**b6)
        width = 0.535*width0 + np.sqrt(0.217*width0**2 + 2.1316e-12*fi**2/theta[..., None])
        delta = 0.0
    else:
        raise ValueError("type must be 'oxygen' or 'water'")
    ff = f[..., None]
    return (ff/fi) * ((width-delta*(fi-ff))/((fi-ff)**2+width**2) +
                      (width-delta*(fi+ff))/((fi+ff)**2+width**2))


def ND(freq, p, e, T):
    """P.676-13 dry continuum N''_D (Debye + pressure-induced nitrogen)."""
    f, p, e, T = np.broadcast_arrays(np.asarray(freq, float), np.asarray(p, float),
                                     np.asarray(e, float), np.asarray(T, float))
    if np.any(f < 0) or np.any(p < 0) or np.any(e < 0) or np.any(T <= 0):
        raise ValueError("Require f,p,e >= 0 and T > 0")
    theta = 300.0/T
    d = 5.6e-4*(p+e)*theta**0.8
    # Equation (8): the Debye and nitrogen terms are additive inside brackets.
    with np.errstate(divide="ignore", invalid="ignore"):
        debye = 6.14e-5 / (d*(1.0+(f/d)**2))
    nitrogen = 1.4e-12*p*theta**1.5 / (1.0+1.9e-5*f**1.5)
    # The d=0 limit is zero absorption for a vacuum / zero-pressure profile.
    debye = np.where(d > 0, debye, 0.0)
    return f*p*theta**2*(debye+nitrogen)


def NbisN(freq, p, e, T):
    """Dry continuum contribution N''_D(f), retained for API compatibility."""
    return ND(freq, p, e, T)


def _line_sum(freq, type, p, e, T):
    strengths = linestrength_S(type, p, e, T)
    shapes = lineshape_F(freq, type, p, e, T)
    return np.sum(strengths*shapes, axis=-1)


def NbisO(freq, p, e, T, bNitrogen=True):
    """Oxygen line contribution, optionally including the P.676 dry continuum.

    Historically ``bNitrogen=False`` incorrectly returned zero. It now returns
    the oxygen lines alone; ``bNitrogen=True`` preserves the default combined
    oxygen + dry-continuum behaviour.
    """
    oxygen = _line_sum(freq, "oxygen", p, e, T)
    return oxygen + ND(freq, p, e, T) if bNitrogen else oxygen


def NbisWater(freq, p, e, T):
    """Water-vapour line contribution, including the 1 780 GHz pseudo-line."""
    return _line_sum(freq, "water", p, e, T)


def gasattenuation(freq, p=None, e=None, T=None):
    """P.676-13 specific gaseous attenuation in dB/km (frequency in GHz).

    ``p`` is dry-air pressure (hPa), ``e`` is water-vapour partial pressure
    (hPa), and ``T`` is temperature (K). Defaults use the P.835-7 Annex 1
    profile at 0.1 km, converting its total pressure to dry-air pressure.
    Scalar and NumPy array frequencies are supported.
    """
    if p is None:
        p = default_env[0] - default_env[1]
    if e is None:
        e = default_env[1]
    if T is None:
        T = default_env[2]
    f, p, e, T = np.broadcast_arrays(np.asarray(freq, dtype=float),
                                     np.asarray(p, dtype=float),
                                     np.asarray(e, dtype=float),
                                     np.asarray(T, dtype=float))
    if np.any(~np.isfinite(f)) or np.any((f < 1.0) | (f > 1000.0)):
        raise ValueError("P.676-13 line-by-line method is valid for 1 <= frequency <= 1000 GHz")
    if np.any(~np.isfinite(p)) or np.any(~np.isfinite(e)) or np.any(~np.isfinite(T)):
        raise ValueError("Atmospheric pressure, vapour pressure and temperature must be finite")
    if np.any(p < 0) or np.any(e < 0) or np.any(T <= 0) or np.any((p+e) <= 0):
        raise ValueError("Require p,e >= 0, p+e > 0 and T > 0")
    result = 0.1820*f*(NbisO(f, p, e, T) + NbisWater(f, p, e, T))
    return float(result) if np.ndim(result) == 0 else result


# Explicit descriptive alias for new code; the historic API remains unchanged.
specific_attenuation = gasattenuation


if __name__ == "__main__":
    import matplotlib.pyplot as plt
    f = np.arange(1.0, 1001.0, 1.0)
    env = atmosphere_environment(Z=0.0)
    p_dry = env[0] - env[1]
    standard = gasattenuation(f, p_dry, env[1], env[2])
    dry = gasattenuation(f, p_dry, 0.0, env[2])
    fig, ax = plt.subplots()
    ax.semilogy(f, standard, label="Standard: 7.5 g/m³ at surface")
    ax.semilogy(f, dry, label="Dry: 0 g/m³")
    ax.set(xlabel="Frequency (GHz)", ylabel="Specific attenuation (dB/km)",
           title="ITU-R P.676-13 Figure 1 reproduction")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    plt.show()
