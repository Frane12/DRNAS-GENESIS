# Fixed-shell pressure lemma and cumulative tail target

Status: elementary spatial estimate proved; uniform-in-time summability open.

Let u be a smooth unforced incompressible Navier–Stokes solution on R^3,
with finite energy E=||u||_2^2/2, enstrophy Z=||omega||_2^2/2,
strain S and s=|omega|^2/2-|S|^2=Delta p.
At a point x with unit vector xi put

    K_xi(theta)=3(xi.theta)^2-1,
    J(a,b)=(1/(4 pi)) integral_(a<|z|<b) K_xi(z/|z|) s(x+z)/|z|^3 dz.

The angular mean of K_xi is zero, K_xi is even, and |K_xi|<=2.
For fixed 0<a<b, ||s||_1<=2Z because integral |S|^2=Z.
Thus |J(a,b)|<=Z/(pi a^3), and integral_0^T |J|<=E0/(2 pi nu a^3).
The same local-shell estimate applies on a periodic box to balls inside
the injectivity radius, using unprojected s and the box energy.

Subtract s(x)+grad s(x).z inside the shell; both terms integrate to zero.
Taylor's theorem gives, with H=sup_(|y-x|<=b)||Hess s(y)||_op,

    |J(a,b)| <= H (b^2-a^2)/2.

This also gives |J(0,a)|<=H a^2/2. For r_j=delta 2^(-j),
the series of shells converges absolutely for a fixed smooth field.
The estimate is not uniform as time approaches a potential singularity.

At any chosen active weighted-stretch maximizer, let W=w*rho in [0,1],
B=1+L^2. The normalized anisotropic term is W J(0,delta)/B.
Every finite set of outer shells is time integrable by energy.
A sufficient remaining condition for the pressure part is

    sup_(t<T*) integral_0^t W J(0,r_J)/B ds < infinity

for any fixed J (or a uniform upper bound for the full signed shell sum).
A stronger sufficient condition is integral_0^T* W H/B ds < infinity.
Neither condition follows from the energy inequality alone.
Control of the other local source terms also remains necessary.

Numerics: the observer uses the retained Poisson source s_N. Its L1 bound
uses Parseval, Vol*sqrt(sum |s_hat|^2), not an unjustified assertion
||s_N||_1<=2Z. Its Hessian bound is sum |k|^2 |s_hat|. The exact spherical
Fourier multipliers are -[3(xi.khat)^2-1] (g(b|k|)-g(a|k|)),
g(x)=integral_0^x j_2(y)/y dy=1/3-j_1(x)/x. The complete inner-ball
contribution is retained. The bound and reconstruction are checked at
sampled grid maximizers. Sub-grid shells describe a finite polynomial,
not independently resolved scales. The time quadratures and projection
residuals are not continuum certificates.
