"""Check the hand-factored moiety2 forms against the (A)/(B) strings in moiety2_optb.txt."""

import sys

from sympy import expand, symbols, sympify

txt = open(sys.argv[1]).read().splitlines()


def get(section, name):
    on = False
    for line in txt:
        if line.startswith(section):
            on = True
        elif on and line.strip().startswith(name + ' = '):
            return sympify(line.split(' = ', 1)[1])
    raise KeyError(name)


s = symbols('ADP ATP NAD NADH ecR2_S1 ecR3_S2 ecR4_S3 ecR1_S1 ecR2_S2 ecR1_ATP ecR3_ATP '
            'ecR1_ADP ecR3_ADP ecR5_NAD ecR5_NADH ecR6_ATP ecR7_ATP ecR6_ADP ecR7_ADP')
(ADP, ATP, NAD, NADH, e2S1, e3S2, e4S3, e1S1, e2S2, e1ATP, e3ATP, e1ADP, e3ADP, e5NAD,
 e5NADH, e6ATP, e7ATP, e6ADP, e7ADP) = s
P = e2S1 * e3S2 * e4S3
adp_a = ADP * (e6ATP - e7ATP) - ATP * (e6ADP - e7ADP)
adp_b = (e6ATP - e7ATP) / ATP - (e6ADP - e7ADP) / ADP
forms = {
    'ccNADH_R1': (NAD * P * adp_a, P / NADH * adp_b),
    'ccNAD_R6': (NADH * (ADP * (e1ATP * e2S1 * e3S2 + e1S1 * e2S2 * e3ATP)
                         - ATP * (e1ADP * e2S1 * e3S2 + e1S1 * e2S2 * e3ADP)) * e4S3,
                 ((e1ATP * e2S1 * e3S2 + e1S1 * e2S2 * e3ATP) / ATP
                  - (e1ADP * e2S1 * e3S2 + e1S1 * e2S2 * e3ADP) / ADP) * e4S3 / NAD),
    'ccJR1_R1': (P * (NAD * e5NADH - NADH * e5NAD) * adp_a,
                 P * (e5NADH / NADH - e5NAD / NAD) * adp_b),
}
for name, (fa, fb) in forms.items():
    ok_a = expand(fa - get('(A)', name)) == 0
    ok_b = expand(fb - get('(B)', name)) == 0
    ok_c = expand(fb - get('Current', name)) == 0
    print(name, 'A', ok_a, 'B', ok_b, 'current', ok_c)
