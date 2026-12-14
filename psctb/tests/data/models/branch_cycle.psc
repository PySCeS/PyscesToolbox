FIX: X0 X5 X6

R1:
    X0 = A
    V1*X0/(1 + C/Ki + X0)
R2:
    A = B
    k2*A - k2r*B
R3:
    B = C
    k3*B/(1 + D/Ka)
R4:
    C = X5
    k4*C
R5:
    B = D
    k5*B
R6:
    D = X6
    k6*D
R7:
    D = A
    k7*D

A = 1
B = 1
C = 1
D = 1
X0 = 5
X5 = 1
X6 = 1
V1 = 10
Ki = 0.5
k2 = 3
k2r = 1
k3 = 2
Ka = 1
k4 = 1
k5 = 1
k6 = 0.5
k7 = 0.3
