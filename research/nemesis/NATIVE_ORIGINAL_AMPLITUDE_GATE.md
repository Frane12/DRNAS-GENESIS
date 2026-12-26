# Explicit original amplitude w and adaptive pair gates

Addition to native original full-h audit: actual w=(|U|+|V|)/2, not normalized mask. Retain cν=1,R0=2π,δ=.5,M=Z conditional; define Q=M/Z0, c_p=c_p'=1, d=√[(Z+a)/(ZA2)], Rpair=max(Q^-1.5,min(R0,d)), high threshold sqrt(A2/Z). Numerical illustration of free constants, not master masks. 

|t|w/Wcrit|d²/(wT)|w/√(A2/Z)|r/Rpair|outer low|high adaptive|
|---|---|---|---|---|---|---|
|0.5615000000000001|0.032932793664546774|1.828717702271937|1.0357706204686898|1.3210319815607272|true|false|
|0.586|0.031197756268951826|1.7912941398886315|1.0105802323344495|1.306224351643037|true|false|
|0.5915|0.0308086559879178|1.7826078371768836|1.0046610130583364|1.3027974082733575|true|false|
|0.6000000000000001|0.030208452570288397|1.7689864036113216|0.9953367027939881|1.2974282470008527|true|false|
|0.7262500000000022|0.017035193421687442|34.57872303835354|0.8973187877617359|3.8669212611968957|true|false|
|0.7534999999999992|0.01497193920821564|36.580693365327235|0.8453982867059397|4.078188728503807|true|false|
All six meet illustrative outer-low gates and surviving increment criterion; none meet adaptive high-w inner pair criterion. M=Z conditional and no actual full spatial mask integral, no uniform conclusion. All Q and Gamma-L signed data are in accompanying JSON, per coordinate. No extra dissipation allocated.
