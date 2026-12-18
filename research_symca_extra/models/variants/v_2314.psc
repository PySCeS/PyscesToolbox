FIX: X0 X4

R2:
    S1 + NAD = S2 + NADH
    kf2*S1*NAD - kr2*S2*NADH

R3:
    S2 + ADP = S3 + ATP
    kf3*S2*ADP - kr3*S3*ATP

R1:
    X0 + ATP = S1 + ADP
    kf1*X0*ATP - kr1*S1*ADP

R4:
    S3 + NADH = X4 + NAD
    kf4*S3*NADH - kr4*X4*NAD

X0 = 10
X4 = 1
S1 = 1
S2 = 1
S3 = 1
ATP = 1
ADP = 1
NAD = 1
NADH = 1

kf1 = 1
kr1 = 0.5
kf2 = 1
kr2 = 0.5
kf3 = 1
kr3 = 0.5
kf4 = 1
kr4 = 0.5
