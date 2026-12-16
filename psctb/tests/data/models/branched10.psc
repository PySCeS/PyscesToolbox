FIX: X0 X2 X4 X6 X8 X10

R0:
    X0 = A1
    V0*X0/(1 + A10/Ki)

R1:
    A1 = A2
    k1*A1 - k1r*A2

R2:
    A2 = A3
    k2*A2 - k2r*A3

R3:
    A3 = A4
    k3*A3 - k3r*A4

R4:
    A4 = A5
    k4*A4 - k4r*A5

R5:
    A5 = A6
    k5*A5 - k5r*A6

R6:
    A6 = A7
    k6*A6 - k6r*A7

R7:
    A7 = A8
    k7*A7 - k7r*A8

R8:
    A8 = A9
    k8*A8 - k8r*A9

R9:
    A9 = A10
    k9*A9 - k9r*A10

B2:
    A2 = X2
    b2*A2

B4:
    A4 = X4
    b4*A4

B6:
    A6 = X6
    b6*A6

B8:
    A8 = X8
    b8*A8

B10:
    A10 = X10
    b10*A10

C1:
    A1 = A3
    c1*A1

C3:
    A3 = A5
    c3*A3

C5:
    A5 = A7
    c5*A5

C7:
    A7 = A9
    c7*A7

A1 = 1
A2 = 1
A3 = 1
A4 = 1
A5 = 1
A6 = 1
A7 = 1
A8 = 1
A9 = 1
A10 = 1
X0 = 10
X2 = 1
X4 = 1
X6 = 1
X8 = 1
X10 = 1
Ki = 1
V0 = 10
k1 = 3
k1r = 1
k2 = 3
k2r = 1
k3 = 3
k3r = 1
k4 = 3
k4r = 1
k5 = 3
k5r = 1
k6 = 3
k6r = 1
k7 = 3
k7r = 1
k8 = 3
k8r = 1
k9 = 3
k9r = 1
b2 = 0.5
b4 = 0.5
b6 = 0.5
b8 = 0.5
b10 = 0.5
c1 = 0.3
c3 = 0.3
c5 = 0.3
c7 = 0.3
