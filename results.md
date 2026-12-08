# check.py output

## 1. Brute force against the transfer rules

n =  1:      1 avoiders,    1 states, state multiset = transfer rules
n =  2:      2 avoiders,    2 states, state multiset = transfer rules
n =  3:      5 avoiders,    4 states, state multiset = transfer rules
n =  4:     15 avoiders,    7 states, state multiset = transfer rules
n =  5:     52 avoiders,   11 states, state multiset = transfer rules
n =  6:    201 avoiders,   16 states, state multiset = transfer rules
n =  7:    843 avoiders,   22 states, state multiset = transfer rules
n =  8:   3764 avoiders,   29 states, state multiset = transfer rules
n =  9:  17659 avoiders,   37 states, state multiset = transfer rules
n = 10:  86245 avoiders,   46 states, state multiset = transfer rules

legal extension <=> active label: checked on all 136499 one-letter extensions of avoiders of length < 10

## 2. He's functional equation (4), coefficientwise

K T = z(1-v)(u-v) + z v(u-v)(a+zu) H(u) - z v^2 (1-v) G(v) holds for the coefficients of z^0..z^22

## 3. J'(1) = 0

z - (1-2z) G(1) + z G'(1) = 0 through z^22

## 4. He's scalar equation (10) at rational v

P(v) (J0(v) - M - z P(v)) at v = 2, 3, -1, 1/2, 5/3: the same Laurent series through z^19
c(z) = (1) z^-2 + (1) z^-1 + (-1) z^1 + (-2) z^2 + (-4) z^3 + ...   (leading term z^-2, as claimed)

## 5. Guttmann-Kotesovec cubic (3.1), branch Y(0) = 1

Y has integer coefficients; 12 z^3 (y1 + Y/(12 z^3)) has zero z^0, z^1, z^2 terms; all coefficients divisible by 12
F = y1 + Y/(12 z^3) equals the transfer-rule counts for n = 0..300, and OEIS A202062 (n = 0..27)
a(300) = 780882915062164766958991671417959982579419818946963423312319950129397645216713361754337792573464483567357641403734013427283362472670872587367431379536581163951243217015610448482075637062611021635129614173164897628179556984941847127353844449667879497
printed form y2/(12x^3) - y1: the z^-3 pole cancels only if y2(0) = -1, but PGK(0, -1) = 2 != 0, so the rational term must be added

## 6. Guttmann-Kotesovec recurrence

(2n^2+n)u(n) + ... + (2n^2+31n+120)u(n+5) = 0 for n = 0..295

All checks passed.
