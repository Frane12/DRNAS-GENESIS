# Row480 material compression and discharge — ongoing paired continuation checkpoint

25 December 2026. **Actual full periodic dealiased 3D flow, same accepted row480 history, ongoing run.** Both N24 lanes and N32 base exactly reproduce respective prior t=.2 full Fourier-array SHA256 from extension b85860bb5ea2e16500b1a5dbdc6c2ffe9b5f3e37, material separation matches <1e−14. New N32 dt/2 independently reproduces initial history and agrees with N32 base at .2. No field or material-pair reset. Strict all-stage+endpoint palinstrophy-tail gate1e−4, conservative CFL. Parent target T=1.5 as resolution permits; adapt both native lanes simultaneously from accepted states before the gate at stage max≥4e−5.

N24 base/half reached .2515 and stopped at strict tail gate (accepted tail9.90647e−5; rejected next-stage not accepted). At accepted .2515 true stock176.917195, q−2.220864, material rate+306.76817, H−.09741537; not a physical turn.

N32 pair adapted both from accepted t=.316 to N48 after prethreshold, before exceeding 1e−4. Embedding keeps exact same Fourier coefficients, particle history and energy counters.

## Accepted N32→N48 progress at archive time (dt=.0005; half-step independent control in JSON)

|t|N|rho|q|unweighted J_ex|actual J_K_ex|P|ν endpoint force|moving-kernel contribution|material derivative|H|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.2|32|.911273985|−2.56985271|37.4363560|160.7792555|−925.68384|−115.85695|1360.22430|+318.68351|−.20959173|
|.316|48|.657748399|−1.82775482|17.1621142|196.0084301|−1171.39726|−178.85349|1634.00787|+283.75712|−.03634186|
|.4|48|.522935960|−1.39772359|9.59282948|218.0140912|−1276.07055|−235.05831|1748.14965|+237.02079|−.07938925|
|.5|48|.403865323|−1.00408907|4.82625351|238.1133782|−1305.35271|−307.36563|1775.99086|+163.27252|−.28500081|
|.6|48|.318393867|−.72198664|2.49168164|250.8891222|−1234.65122|−375.89626|1706.74074|+96.19326|−.61096435|

Actual N48 accepted-stage tail at .6≈1.41191e−5, both temporal lanes agree in stock to ~1.2e−9. No material stock turn yet in archived prefix. Negative global H at these checkpoints, local growth during global declining enstrophy. The moving material geometric contribution remains positive because q<0, pressure and true viscous endpoint force negative; their signed sum is positive but decreases. Moving-kernel contribution is geometric, not a physical energy or new dissipation. Raw master-preallocation source remains a separate ledger, not material derivative. Process still running when checkpoint recorded; no claim of later data, no global conclusion.

Reproduction: same SHA-verified original CORE artifact and code as earlier panel; see audit_row480_full_cycle.py. This code prints checkpoints and terminal traces of accepted states; present JSON includes actual N24 terminal and verified progress through .6, not fabricated N48 terminal. Reserve ¾D3 undebited by local diagnostics.
