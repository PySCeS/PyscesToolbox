FIX: X0 X1 X2 X3 X4

R0:
    X0 = A1
    V0*X0/(1 + A4/Ki)

R1:
    A1 = A2
    k1*A1 - k1r*A2

R2:
    A2 = A3
    k2*A2 - k2r*A3

R3:
    A3 = A4
    k3*A3 - k3r*A4

B1:
    A1 = X1
    b1*A1

B2:
    A2 = X2
    b2*A2

B3:
    A3 = X3
    b3*A3

B4:
    A4 = X4
    b4*A4

C1:
    A1 = A3
    c1*A1

A1 = 1
A2 = 1
A3 = 1
A4 = 1
X0 = 10
X1 = 1
X2 = 1
X3 = 1
X4 = 1
Ki = 1
V0 = 10
k1 = 3
k1r = 1
k2 = 3
k2r = 1
k3 = 3
k3r = 1
b1 = 0.5
b2 = 0.5
b3 = 0.5
b4 = 0.5
c1 = 0.3
