# Actual signed material Leibniz component results
Run 51933182329 SUCCESS, read-only exact stored-data contractions. Each table entry ordered j=0..n in derivative of relative gradient T. Pressure contribution uses −binomial(n,j) sym(T^(j)):tf(delta Hp^(n−j)); viscosity ν binomial T^(j):delta LapG^(n−j); nonlinear self sum over gradient product derivative index. Full per-j,k strain/rotation products included in JSON. No spectral recomputation. Agreement with archived original source derivatives max scaled <=6.6e−16; Γ derivative verified. The actual pressure material Hessian evolution combines local time and advective effect, not separable from stored Hp(t) derivatives alone.
| seed/time/order | pressure by j | nonlinear self by j | viscosity by j |
|---|---|---|---|
| blind-GSH-04/0.382/2 | 8.984624, -15.109181, 0.070514 | -1.309486, -5.411140, -15.889242 | -3.002901, -8.062824, 1.527155 |
| blind-GSH-04/0.382/3 | -110.161164, -50.887357, 129.552858, -20.100906 | 7.386013, 7.178096, 12.554658, 6.844463 | -6.442764, -5.165984, 12.178151, -3.035306 |
| blind-GSH-04/0.000/2 | 76.819492, -4.425146, -10.677040 | -10.920331, 1.523269, 0.262226 | 0.590484, -13.048623, 2.439565 |
| blind-GSH-04/0.000/3 | 42.606576, -375.463205, 364.772948, -42.806424 | 18.910443, -74.664963, -42.390607, -93.420486 | -6.715916, 7.779607, 13.829849, -11.222610 |
| blind-GSH-02/0.000/2 | 125.717782, -58.177385, -21.869461 | -13.952529, -29.294279, -26.549480 | -16.584567, -14.820809, -2.727296 |
| blind-GSH-02/0.000/3 | -495.423738, -689.316627, 344.906342, -97.139826 | -89.107687, 100.417634, 122.617671, -58.352383 | 4.394143, 85.260459, 44.439693, -12.387302 |
| blind-GSH-02/0.386/2 | -59.541304, 24.083458, 14.730511 | 13.149944, 11.423622, 0.839425 | -19.475784, -8.416389, -2.024592 |
| blind-GSH-02/0.386/3 | -303.721305, -85.966572, 163.735387, -60.441911 | 91.448770, 83.084922, 146.985893, 30.503417 | -21.729003, -55.705494, -34.608120, 10.409445 |
Main mechanisms on known missed events:
* Seed04 pressure curvature at t0: +76.819492 (material Hessian second derivative at fixed relative strain) opposed by −4.425146 mixed and −10.677040 relative strain curvature, giving +61.717307. Third derivative cancels +42.606576−375.463205+364.772948−42.806424=−10.890106. At actual t=.382 second derivative is −6.054043 with opposite regime +8.984624−15.109181+.070514, mixed term dominates. No uniform sign.
* Seed02 viscosity curvature initial: −16.584567−14.820809−2.727296=−34.132671; actual Laplacian second material derivative and mixed evolution dominate together. Third +4.394143+85.260459+44.439693−12.387302=121.706992. At .386 all quadratic terms adverse −19.475784−8.416389−2.024592=−29.916765; third now −101.633172. No monotone assumption.
* Seed02 nonlinear self curvature initially −69.796288, actual strain×strain −72.037958 partly opposed by rotation×rotation +12.660919, strain×rotation −5.493751 and rotation×strain −4.925498. Third changes to +75.575235. At .386 self″ +25.412991 and self‴ +352.023002: nonlinear feedback can enhance later production. No sign guessed from rotation alone.
These are actual local material derivatives on native fields, not separate universal bound or certified future event. No extra D3 used.
