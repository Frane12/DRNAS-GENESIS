# Kvantificirana klasa nemonotonog odziva

Nastavak egzaktnog svjedoka u README.md (1aa10fcc). Neforsirani NS na 2π-periodičkom T³, ν=1, volumenski srednji L², nulti srednji tok. Ovo nije tvrdnja globalnog postojanja za sve L² perturbacije.

## Referentna deformacija, bez budućih podataka

Referentna rješenja su u=(10e^(−t)sin y,0,0) i v=(fε(y,z,t),εe^(−t)sin z,0), ε=0.1. Pišemo fε=Im(e^(iy)e^(−t)b(z,t)). Egzaktna jednadžba b je

b_t=b_zz−iεe^(−t)sin z b, b(0)=10.

Iz (∂t−∂zz)|b|²=−2|b_z|² slijedi ||b||∞≤10. Derivirana jednadžba b_z ima isti imaginarni potencijal i dodatni izvor −iεe^(−t)cos z b, s početnim b_z=0; primjenom maksimum principa na regularizirani modul slijedi ||b_z||∞≤10ε(1−e^(−t))≤1. Svaka simetrična van-dijagonalna komponenta u S(v) ima operatorsku normu jednaku svojoj apsolutnoj vrijednosti. Zbrajanjem tri para dobivamo ||S(u)||op,∞≤5e^(−t), ||S(v)||op,∞≤5.55e^(−t).

## Klasa neovisnih promjena oba polja

Neka su ũ₀=u₀+a, ṽ₀=v₀+c, gdje su a,c proizvoljna glatka solenoidalna polja nultog srednjeg toka i ||a||₂,||c||₂≤δ. Ne moraju imati iste faze, geometriju, spektar ni polarizaciju. Za svaki zajednički glatki prefiks dviju modificiranih evolucija iz egzaktne relativne energetske bilance prema referentnim rješenjima slijedi

||ũ(t)−u(t)||₂≤δ exp[5(1−e^(−t))],
||ṽ(t)−v(t)||₂≤δ exp[5.55(1−e^(−t))].

Dakle za D(t)=||v(t)−u(t)||₂ i D̃(t)=||ṽ(t)−ũ(t)||₂,

|D̃(t)−D(t)|≤δ{exp[5(1−e^(−t))]+exp[5.55(1−e^(−t))]}.

Nema pretpostavke o predznaku buduće deformacije modificiranih polja. Konstante su samo egzaktna ograda referentne deformacije. Za H=||v−u||²/2 iz README.md vrijedi D=√(2H).

## Konkretna stroga klasa δ≤3/20000

Analitički ostatak iz README.md daje gornju/donju ogradu D(t)=ε√(e^(−2t)/2+25t²e^(−4t)) ± ε²10t²/4. U tablici su konzervativno zaokružene ograde, uključujući neovisne promjene:

| t | donja D̃ | gornja D̃ |
| --- | ---: | ---: |
| 0 | 0.070410 | 0.071011 |
| 1/40 | 0.069624 | 0.070340 |
| 1/4 | 0.091177 | 0.096234 |
| 8 | 0 | 0.004745 |

Za zadnji red upotrijebljena je Poincaréova energetska ograda za modificirane putanje, s nultim srednjim tokom: D̃(8)≤(√50+√50.005+2δ)e^(−8). Brojevi su provjereni racionalnom aritmetikom s vanjskim zaokruživanjem na mreži 10^(−28). Za exp(x), 0≤x≤8, parcijalni zbroj do n=48 je donja ograda, a ostatak je odozgo ograničen s (50/42)x^49/49!, jer su naknadni omjeri ≤8/50; exp(−x)=1/exp(x). Korijen je omeđen cjelobrojnim korijenom na istoj mreži.

Stoga vrijedi D̃(1/40)<D̃(0)<D̃(1/4) i D̃(8)<D̃(0) na svakom zajedničkom glatkom prefiksu do navedenog vremena. Ovo jamči strogi slijed pad/rast/pad za cijelu opisanu klasu koja postoji do t=8, ne samo jednu simulaciju i ne samo istu perturbaciju na oba polja. U dovoljno malom Hˢ susjedstvu (s>5/2, standardna stabilnost oko glatkih referenci na konačnom vremenu) osigurava se i postojanje do navedenog T; sam eksplicitni L² radijus nije dokaz klasične egzistencije kroz taj interval. Za polja s većom perturbacijom ili drugom domenom nije dano automatsko jamstvo. Ograde fiksnih vremena ne jamče predznak početne derivacije svih promjena ni točan trenutak obrata.

Klasifikacija je matematički utemeljena na punom NS operatoru i njegovoj relativnoj energiji. Ne uvodi se dodatna disipacijska rezerva. ¾D₃ netaknuto. Globalna regularnost OTVORENA.
