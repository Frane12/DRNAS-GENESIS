# BRAKE-LAW14: REFINE15 spatial archive replay

This is a periodic, sampled comparison, not a continuum certificate. Three full archive SHA-256 values are pinned in `replay.py`; downloads also pass ZIP CRC. [Original run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51065107557); ZIP IDs in CLI order 17557072848, 17564436574, 17578671976. All solvers reached T=.3711904024; reporter then failed on the boolean column. The original reporter's minimal repair only validates and omits the boolean before numeric conversion: self-test and 128 artifact replay pass (exact piecewise-linear Q, Z integration: J+ = .03560873061061624, Jnear=0 at both radii). The independent NumPy replay below labels cheaper trapezoids *_samples, not that exact-in-interpolant rule.

On each of 217 common timestamps at each fixed R, the standardized global G and Q satisfy the phase identity. Near = the high-pass strain channel over the whole periodic box, not a spatial core; Hnear=Bnear−D. At R=.5 Hnear max +2821.75→−26.30 when going 96³→128³; 76→0 active samples. The 96³ half-step agrees with 96³ base, not with 128³. There is no 128³ near-active source integral; the **ungated** `(g_full_frozen−g_projected)Z` dose is .09527→.07381, not zero. The same 96³ near-event endpoints are used as *fixed comparison windows*, not as detected 128³ events. In those three windows, signed projected gradient production offset by viscous removal rises from 30.56/61.24/80.46% to 39.82/71.30/86.44%; at the endpoint V/N is 91.30→92.87%, with D still growing. Both stock maxima are right-censored and global Q remains positive. Direction/magnitude budgets are shown separately in JSON.

G peaks at .04296185 in all three lanes, with value .002086309→.002086292, but its integrated energy-clock dose is .02821257→.02723747 (−3.456%) and terminal global Q changes +35.0%. The final phase D/B stays approximately .9455 at both resolutions (below unity). Dissipation/high derivative tails still reach 72.5/90.48% at 128³; retained kη min .4853. No resolved universal activation law follows.

```sh
python replay.py REFINE96.zip REFINE96_DT2.zip REFINE128.zip
python check_law14.py
```

See the accompanying conditional exact stock-response inequality. No new DNS or Actions workflow.
