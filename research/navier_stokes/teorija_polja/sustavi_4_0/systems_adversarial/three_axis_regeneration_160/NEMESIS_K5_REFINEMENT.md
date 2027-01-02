# NEMESIS: K5 three-axis material reopening on refined native periodic fields

Full incompressible 3DNS Fourier Galerkin replay, frozen opt09 K5 initial field, ν=1e−4, exact integer (N−1)//3 cutoff, rotational Leray RHS, double-precision native C++ FFTW RK4, no reset, no extra dissipation. Same 7168 original C/N/O initial labels with order8 and order10 periodic particle interpolation; independent Sobol replication also tracked on the same fluid. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## Integer mode audit

At N160 K=53, the old Python grid construction fftfreq(N)*N produces some values 53.00000000000001. A raw <=K cutoff excludes 33,921 legitimate retained coefficients (584,325 instead of 618,246). Native C++ uses integer modes; the diagnostic now explicitly rounds all k before recomputing k², inverse and masks. N96 and N128 masks unchanged. Invalid earlier N160 diagnostic outputs were discarded.

## Instantaneous same-G eigen slopes versus fixed Cartesian projections

G=½⟨ωωᵀ⟩ in one fixed initial material C zone; B=G′=sym⟨ω(D_tω)ᵀ⟩. For simple eigenvalues, λ_i′=e_iᵀB e_i, not an eigenvalue of B. The three fixed-coordinate derivatives are diag B. All listed values use the same material field, same instant, no axiswise synthesis.

| N | dt | t | λ′(G) | diag B | D tail |
|---:|---:|---:|---|---|---:|
|96|0.0025|0.325|-0.9762112, -2.309665, -550.8683|-95.33338, -305.7289, -153.0919|0.0420355|
|96|0.0025|0.35|+0.1815294, -1.54186, -481.3258|-82.318, -263.855, -136.5132|0.0615815|
|96|0.0025|0.375|+0.263275, -0.2957523, -431.463|-74.94602, -232.6974, -123.8521|0.0855444|
|96|0.0025|0.4|+0.6755045, +0.111914, -353.5221|-59.18743, -185.6033, -107.944|0.113017|
|96|0.0025|0.425|+1.028539, +1.933235, -346.9329|-62.83668, -187.761, -93.37344|0.143225|
|96|0.0025|0.45|+2.882854, +7.290791, -199.2139|-34.04947, -86.1104, -68.8804|0.176093|
|96|0.0025|0.475|+3.968267, +8.568725, -250.9435|-31.49715, -133.3806, -73.5287|0.21234|
|96|0.00125|0.325|-0.9762106, -2.309664, -550.8683|-95.3334, -305.7289, -153.0919|0.0420355|
|96|0.00125|0.35|+0.1815306, -1.54186, -481.3258|-82.31801, -263.855, -136.5132|0.0615815|
|96|0.00125|0.375|+0.2632736, -0.295748, -431.463|-74.94602, -232.6974, -123.8521|0.0855444|
|96|0.00125|0.4|+0.6755005, +0.1119258, -353.5222|-59.18743, -185.6033, -107.944|0.113017|
|96|0.00125|0.425|+1.02856, +1.933239, -346.9329|-62.83668, -187.761, -93.37344|0.143225|
|96|0.00125|0.45|+2.882846, +7.290781, -199.2139|-34.04951, -86.11035, -68.88043|0.176093|
|96|0.00125|0.475|+3.968261, +8.568725, -250.9437|-31.49717, -133.3808, -73.52876|0.21234|
|128|0.0025|0.325|-1.910071, -2.094979, -556.9714|-96.39786, -311.0698, -153.5088|0.0171522|
|128|0.0025|0.35|-0.7310962, -1.421506, -479.29|-84.76496, -260.8135, -135.8641|0.0268947|
|128|0.0025|0.375|+0.2772101, -0.9973203, -411.9155|-72.88083, -220.2974, -119.4573|0.0399017|
|128|0.0025|0.4|+1.551261, -0.7150698, -375.5784|-67.90284, -202.1324, -104.707|0.056925|
|128|0.0025|0.425|-0.3978532, +3.008663, -320.1736|-53.49714, -171.6623, -92.40334|0.0787805|
|128|0.0025|0.45|+0.9520565, +3.174095, -267.2046|-40.41824, -140.3219, -82.33829|0.1059|
|128|0.0025|0.475|+0.7500014, +1.624415, -226.5362|-43.64227, -116.8558, -63.66368|0.139217|
|128|0.00125|0.325|-1.910073, -2.094983, -556.9714|-96.39786, -311.0698, -153.5088|0.0171523|
|128|0.00125|0.35|-0.7310957, -1.421505, -479.2901|-84.76497, -260.8136, -135.8641|0.0268947|
|128|0.00125|0.375|+0.2772076, -0.9973214, -411.9154|-72.88084, -220.2974, -119.4573|0.0399017|
|128|0.00125|0.4|+1.551264, -0.7150704, -375.5784|-67.90286, -202.1323, -104.707|0.0569251|
|128|0.00125|0.425|-0.3978585, +3.008673, -320.1735|-53.49712, -171.6622, -92.40339|0.0787805|
|128|0.00125|0.45|+0.9520528, +3.174136, -267.2045|-40.41824, -140.3218, -82.33827|0.1059|
|128|0.00125|0.475|+0.7499743, +1.624418, -226.5363|-43.64229, -116.8559, -63.66373|0.139217|
|160|0.0025|0.325|-1.957202, -2.692888, -555.5497|-95.79326, -309.0007, -155.4059|0.00870974|
|160|0.0025|0.35|-1.323917, -1.850678, -482.6249|-81.96697, -264.6741, -139.1585|0.0146021|
|160|0.0025|0.375|-0.5973986, -0.8696673, -424.3266|-74.383, -229.3107, -122.0999|0.0228846|
|160|0.0025|0.4|-0.1705527, -0.4955584, -362.582|-65.12086, -193.5678, -104.5594|0.0339192|
|160|0.0025|0.425|+0.5077002, +0.3122687, -304.2936|-52.88871, -158.604, -91.98091|0.0486632|
|160|0.0025|0.45|+3.395911, +0.4712185, -274.5311|-49.75372, -144.458, -76.45219|0.068497|
|160|0.0025|0.475|+3.600724, +4.545965, -244.6008|-37.85956, -130.0226, -68.57202|0.095766|
|160|0.00125|0.325|-1.957204, -2.692893, -555.5497|-95.79323, -309.0007, -155.4059|0.00870979|
|160|0.00125|0.35|-1.323921, -1.850682, -482.625|-81.96692, -264.6741, -139.1585|0.0146022|
|160|0.00125|0.375|-0.5973961, -0.8696686, -424.3267|-74.38298, -229.3108, -122.1|0.0228847|
|160|0.00125|0.4|-0.1705509, -0.495561, -362.582|-65.12089, -193.5679, -104.5593|0.0339192|
|160|0.00125|0.425|+0.507708, +0.3122704, -304.2934|-52.8886, -158.6039, -91.98098|0.0486633|
|160|0.00125|0.45|+3.39594, +0.4712201, -274.5313|-49.75355, -144.4583, -76.45234|0.0684972|
|160|0.00125|0.475|+3.600736, +4.545996, -244.6012|-37.85967, -130.0228, -68.57208|0.0957664|

## Endpoint and replication test: .425→.475

| N | material sampling | Δ λ(G) | Δ diag G |
|---:|---|---|---|
|96|fixed_order8|+0.1390733, +0.2794065, -11.56168|-1.850757, -5.649961, -3.642486|
|96|same_order10|+0.1389363, +0.2792122, -11.56497|-1.851183, -5.651666, -3.643976|
|96|independent_order10|+0.127486, +0.2810127, -13.34268|-2.272412, -6.551101, -4.110673|
|128|fixed_order8|+0.0298396, +0.1538493, -13.62948|-2.293739, -7.141602, -4.010453|
|128|same_order10|+0.0297917, +0.153874, -13.63017|-2.293858, -7.141897, -4.010747|
|128|independent_order10|+0.03852625, +0.1453612, -14.44113|-2.624691, -7.316332, -4.316223|
|160|fixed_order8|+0.09631865, +0.07756297, -13.90889|-2.407713, -7.201722, -4.125578|
|160|same_order10|+0.09632281, +0.07756537, -13.90872|-2.407731, -7.201591, -4.125505|
|160|independent_order10|+0.1072512, +0.05440336, -13.90386|-2.369449, -7.2068, -4.165959|

Both smaller eigenvalues grow over this common endpoint interval on all three grids and all three marker/interpolation replications while all fixed Cartesian diagonal entries fall. At .475 their instantaneous slopes likewise have two positive entries and one large negative entry on all nine variants. The .4 simultaneous sign fails under spatial refinement; at .45 the independent N160 replication has a slightly negative second eigen slope, so the endpoint/.475 evidence is the stronger result. This finite numerical sign phenomenon is not a universal regularity statement.

## Pressure and viscosities: exact signed material second-derivative channel

Material β=D_t²ω, pressure β_p=−H_pω; β_v contains the complete continuum viscous terms; β_e=β−β_p−β_v explicitly retains the Galerkin/projection/interpolation remainder. B′=⟨ααᵀ⟩+sym⟨ωβᵀ⟩. The table gives eigenspace projections of each B′ channel of the same G, not total λ″ (which includes moving-frame coupling).

| N | t | dt | pressure eig-axis channels | viscosity channels | projection β RMS / full β RMS | Htrace sampled-source closure |
|---:|---:|---:|---|---|---|---:|
|96|0.4|0.0025|-37.63248, -25.68341, +1180.998|-0.1595457, -0.07975192, +0.04902675|3930.267 / 3934.889|n/a (not retained)|
|96|0.45|0.0025|-27.06823, -27.99611, +881.3204|-0.3956202, -0.9962443, -7.133927|6930.558 / 6935.307|n/a (not retained)|
|96|0.475|0.0025|-30.31225, -30.7989, +773.5444|-0.3670021, -1.066161, +7.47599|7844.077 / 7842.848|2.84e-13|
|96|0.475|0.00125|-30.31229, -30.79894, +773.5444|-0.3670016, -1.066162, +7.476031|7844.079 / 7842.85|3.41e-13|
|128|0.4|0.0025|-30.61411, -32.96283, +1164.044|-0.5517842, -0.1020802, +4.645158|3780.139 / 3785.942|n/a (not retained)|
|128|0.45|0.0025|-25.56945, -28.94892, +877.8361|-0.2746028, -0.7067705, -2.704238|7025.456 / 7027.948|n/a (not retained)|
|128|0.475|0.0025|-20.98923, -29.17993, +763.9932|-0.0883612, -0.269397, -3.585716|9387.862 / 9388.786|1.85e-13|
|128|0.475|0.00125|-20.98933, -29.18, +763.9932|-0.08835242, -0.2693959, -3.585661|9387.862 / 9388.786|1.56e-13|
|160|0.4|0.0025|-23.75205, -32.28576, +1160.666|-0.2723103, -0.3074038, -0.009826134|3851.184 / 3855.553|2.56e-13|
|160|0.45|0.0025|-23.04549, -20.22562, +880.1954|-1.384332, -0.3799189, -3.672225|6983.383 / 6983.725|1.85e-13|
|160|0.475|0.0025|-24.43586, -18.6466, +768.2273|-1.690198, -1.829719, -3.295344|9755.32 / 9747.9|1.71e-13|
|160|0.475|0.00125|-24.43598, -18.64672, +768.2272|-1.690206, -1.829745, -3.295067|9755.38 / 9747.96|1.85e-13|

Pressure projected onto the two small eig directions is negative at all listed controls, despite positive net trace pressure dominated by the largest eig direction. Thus positive smaller-axis storage slope is not proof of positive direct pressure action there. Explicit projection remainder in β is comparable to the full β; a continuum jerk/curvature estimate is not certified. Spatial modal tails at .475 remain substantial even on N160.

## Same-time global Fourier and fixed material-zone endpoint accounting

| N | exact global ΔZ | Fourier ΔZ bands [0,5),[5,8),[8,15),[15,+) | material C/N/O volume-weighted Δtrace G (original labels) | quadrature residual |
|---:|---:|---|---|---:|
|96|2.5831686|-0.3790283, +0.5525168, +1.171982, +1.237698|-0.02300067, +2.496829, +0.09949326|-0.009847317|
|128|2.64598093|-0.379101, +0.5525942, +1.17609, +1.296397|-0.02775344, +2.623705, +0.0858607|+0.03583119|
|160|2.66300358|-0.3791021, +0.552606, +1.176251, +1.313249|-0.02835042, +2.65214, +0.06477926|+0.02556574|

Neighbor growth dominates the actual full-fluid global increase while the core trace decreases. Both smaller eig directions grow inside the weakening core. Independent Sobol volume quadrature has larger global residual, so precise volume amplitudes remain REFINE. The exact Fourier partition includes every retained mode, and actual receiving transfer and viscosity are stored separately.

## Conclusion and reproducibility

PASS finite Galerkin sign checks: exact integer native solver, temporal controls where available, same-label interpolation controls, independent Sobol sign replication at .475 and .425→.475 endpoint increments. REFINE continuum jerk/pressure-viscosity/projection separation, spatial amplitude and modal tails, outer-volume quadrature. No global proof. Read README.md and reproduce via replay.cpp and audit.py. Full matrices and selected marker jets are stored in JSON/NPZ; compare.json and summary.csv provide all current controls.
