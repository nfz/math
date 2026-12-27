"""Local checks of variance transfer and the small-spread limit.

The covariance calculation is exact. The midpoint integration and normal
tails use floats and are only numerical diagnostics. No simulations or input
files. The finite menu inside the four-cell grid is kept explicit.
"""
from fractions import Fraction as F
from itertools import product
from math import erfc, exp, fsum, pi, sqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def variance_transfer():
    cases = 0
    # Units of variance are per output time. Use three marked blocks, and
    # gaps of length d. Rate b^2=4. Sweep the whole interval of old choices.
    for amin in (0,1):
        gap = 4-amin
        masses = [F(1,16), F(1,8), F(3,16)]
        m = sum(masses)
        timespan = F(1,16)
        require(timespan < m/4, "room")
        for fractions in product((F(0), F(1,2), F(1)),repeat=3):
            extra = [u*gap*t for t,u in zip(masses,fractions)]
            reserve = sum(extra)
            if reserve < gap*m/2:
                continue
            for fraction in (F(0),F(1,5),F(1,2),F(2,3),F(1)):
                E = fraction*gap*timespan
                e = [E*q/reserve for q in extra]
                require(sum(e) == E and all(0 <= a <= b for a,b in zip(e,extra)),
                        "variance allocation")
                require(reserve-E >= gap*m/4, "loss of reserve")
                # Orthogonal split in one increased column, without square roots.
                # G,H expressed in terms of the actual increment X' of variance V'
                # and independent private noise of variance V*(V'-V)/V'.
                Vp, V = 4*timespan, 4*timespan-E
                noise = V*E/Vp
                require((V/Vp)**2 * Vp+noise == V, "simulated old part")
                require((E/Vp)**2 * Vp+noise == E, "moved part")
                require((V/Vp)*(E/Vp)*Vp-noise == 0, "split covariance")
                if E:
                    # Vectors represent W,N1,N2,N3. A Gaussian vector of
                    # independent entries with the following variances.
                    variances = [E]+e
                    rows = [[v/E]+[F(int(i==j))-v/E for j in range(3)]
                            for i,v in enumerate(e)]
                    require([sum(col) for col in zip(*rows)] == [1,0,0,0],
                            "moved sum does not cancel")
                    for i,j in product(range(3),repeat=2):
                        cov = sum(v*x*y for v,x,y in zip(variances,rows[i],rows[j]))
                        require(cov == (e[i] if i==j else 0), "bridge covariance")
                cases += 1
    print("exact split/bridge covariance cases=%d including zero rates and E=0"%cases)


def tail(t):
    return erfc(t/sqrt(2))/2


def small_grid(eta, resolution):
    # Half-window on FOUR cells. At time 0 select first variance u and
    # middle two variances totalling v from their endpoint menus. Last
    # variance changes after observing the first cell.
    h = 1/resolution
    n = 8*resolution
    points = [(i+.5)*h for i in range(n)]
    positive = [0.0]*n
    negative = [0.0]*n
    for u in (.25,(1+eta)/4):
        density = [h*exp(-.5*(h*i)**2/u)/sqrt(2*pi*u) for i in range(2*n)]
        for v in (.5,.5+eta/4,.5+eta/2):
            c, d = v+.25, v+(1+eta)/4
            # f(y)=Phi(y/sqrt(d)) plus the improvement at y>0.
            gain = [tail(y/sqrt(d))-tail(y/sqrt(c)) for y in points]
            # Ignore gains <1e-20 only in this numerical diagnostic.
            while gain and gain[-1] < 1e-20:
                gain.pop()
            for i,x in enumerate(points):
                base = tail(x/sqrt(u+d))
                gain_plus = fsum(g*density[abs(i-j)] for j,g in enumerate(gain))
                gain_minus = fsum(g*density[i+j+1] for j,g in enumerate(gain))
                positive[i] = max(positive[i],1-base+gain_plus)
                negative[i] = max(negative[i],base+gain_minus)
    price = h*fsum(p+q-1 for p,q in zip(positive,negative))
    return price*sqrt(2*pi)/(sqrt(1+eta)-1)


def spread():
    expected = .75+.25/sqrt(.75)
    print("numerical ONLY, four cells with endpoint actions, target %.8f"%expected)
    previous = float("inf")
    for eta in (.25,.025,.0025):
        a,b,c = (small_grid(eta,n) for n in (24,48,96))
        coarse,fine = b+(b-a)/3,c+(c-b)/3
        # The raw midpoint values need not be monotone across different eta.
        # The extrapolation removes the leading smooth quadrature error.
        # Menus switch at kinks, so the result is still only a diagnostic.
        require(abs(b-a)<.0001 and abs(c-b)<.00003, "resolution comparison")
        require(abs(fine-coarse)<.00002, "extrapolation discrepancy")
        require(abs(fine-expected)<previous, "declared sample trend")
        previous = abs(fine-expected)
        print("  eta=%g steps 1/24,1/48,1/96 %.8f %.8f %.8f extrap %.8f"%
              (eta,a,b,c,fine))
    require(previous < .000001, "small spread check")
    actual = 1+(1-sqrt(.5))**2
    print("numerical ONLY, continuum first-variation target %.8f"%actual)
    for m in (4,16,256,4096,65536):
        ratio = .5+fsum(1/sqrt(1-i/m) for i in range(m//2))/m
        require(0 < actual-ratio < (sqrt(2)-1)/m, "left sum error")
        print("  m=%d left sum %.8f"%(m,ratio))


if __name__ == "__main__":
    variance_transfer()
    spread()
    print("PASS declared diagnostics")
