FIX: X0 X1

R1:
    X0 + ATP = S1 + ADP
    k1*X0*ATP - k1r*S1*ADP

R2:
    S1 + ADP = S2 + ATP
    k2*S1*ADP - k2r*S2*ATP

R3:
    S2 + ATP = S3 + ADP
    k3*S2*ATP - k3r*S3*ADP

R4:
    S3 + ADP = S4 + ATP
    k4*S3*ADP - k4r*S4*ATP

R5:
    S4 + ATP = S5 + ADP
    k5*S4*ATP - k5r*S5*ADP

R6:
    S5 + ADP = S6 + ATP
    k6*S5*ADP - k6r*S6*ATP

R7:
    S6 + ATP = S7 + ADP
    k7*S6*ATP - k7r*S7*ADP

R8:
    S7 + ATP = X1 + ADP
    k8*S7*ATP

ATPsynth:
    ADP = ATP
    ks*ADP

S1 = 1
S2 = 1
S3 = 1
S4 = 1
S5 = 1
S6 = 1
S7 = 1
ATP = 1
ADP = 1
X0 = 10
X1 = 1
k1 = 2
k1r = 0.5
k2 = 2
k2r = 0.5
k3 = 2
k3r = 0.5
k4 = 2
k4r = 0.5
k5 = 2
k5r = 0.5
k6 = 2
k6r = 0.5
k7 = 2
k7r = 0.5
k8 = 2
k8r = 0.5
ks = 5
