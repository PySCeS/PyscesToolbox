"""How sympy's latex() renders symbol names that psctb builds from model names."""

from sympy import Symbol, latex

names = [
    'varepsilon__v13_ACAL',  # species ACAL
    'varepsilon__v1_Pi',  # inorganic phosphate
    'varepsilon__v1_Pabs',
    'varepsilon__v1_Xdot',
    'varepsilon__v1_GLCbar',
    'varepsilon__v1_Eta',
    'varepsilon__v1_alpha',  # a parameter called alpha
    'C__JR1_ACAL',
    'ACAL',
    'Pi',
    'alpha',
    'R__JR1_Pi__R2',
]
for n in names:
    print(f'{n:28s} -> {latex(Symbol(n))}')
