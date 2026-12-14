FIX: X0 X1

R1:
    X0 + ATP = S1 + ADP
    k1*X0*ATP - k1r*S1*ADP
R2:
    S1 + NAD = S2 + NADH
    k2*S1*NAD - k2r*S2*NADH
R3:
    S2 + ADP = S3 + ATP
    k3*S2*ADP - k3r*S3*ATP
R4:
    S3 = X1
    k4*S3
R5:
    NADH = NAD
    k5*NADH
R6:
    ATP = ADP
    k6*ATP
R7:
    ADP = ATP
    k7*ADP

S1 = 1
S2 = 1
S3 = 1
ATP = 2
ADP = 1
NAD = 1
NADH = 1
X0 = 10
X1 = 1
k1 = 1
k1r = 0.5
k2 = 2
k2r = 0.3
k3 = 3
k3r = 0.2
k4 = 1
k5 = 1.5
k6 = 0.4
k7 = 2
