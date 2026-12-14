# RAW-SHELL-NS08 — vremenska koherencija i nužni kapacitet prolaza

14.12.2026. | EGZAKTNO: prostorno-vremenska projekcija; UVJETNO: kriterij nastavka; R³ OPEN. Izvori [NS07](RAW-SHELL-NS07.md), [NS05](RAW-SHELL-NS05.md), [NS04](RAW-SHELL-NS04.md). Polazni NS07 HEAD 2a49fa3df4f0f032a7f0bf9c402dce29520d8fad; integracijski HEAD e1ca4b66ddc356d49aca5fb818e9ed8c4f7ebe00, uključuje DOUBLE-LEDGER01. Nije tvrdnja bibliografske novosti.

## Izvod

Pod pretpostavkama NS03–07 (glatko neforsirano solenoidalno rješenje, fizički R³, ν>0), na intervalu I uz trenutni puni G,M,m i prsten ℓ definiramo v=√(ν/M)V, f=F/(2√(νM)), gdje V=√m ℓ̂, F=1_prsten G N̂(ℓ)/√m (nula na m=0). U realnom Fourierovom Hilbertovu skalarnom produktu stavimo d=||v||², s=||f||², j=2 Re<v,f>, l=νR_out/M+D0, e=(J_G−J_ℓ)/M. Sve su veličine stope 1/vrijeme. NS07 točno daje

    P'=e+j−d−l=e+s−||v−f||²−l.

Neka D=∫_I d, S=∫_I s, J=∫_I j, L=∫_I l, δ=P(t1)−P(t0)−∫_I e. Sve su bezdimenzijske. Tada J=δ+D+L. Cauchy–Schwarz u L²(I;H) daje S ≥ J²/(4D)=(δ+D+L)²/(4D) za D>0. D=0 ⇒ J=0 ⇒ δ=−L≤0. Ovo je nužna ograda, ne dovoljan uvjet prolaza. S nije fizička kinetička energija. Ako δ>0, onda S≥δ+L, uz egzaktni višak donje ograde (D−(δ+L))²/(4D). Ako znamo samo ukupni gubitak D+L, slabija je ograda J²/[4(D+L)].

## Prostorna i vremenska neučinkovitost

Za d>0 postavi α=j/(2d), f_perp=f−αv, a za d=0 stavi α=0, f_perp=f. Tada s=α²d+||f_perp||² i Q_cost=∫_{d>0} j²/(4d). Za D>0, α_bar=J/(2D). Ortogonalna projekcija i identitet ponderirane varijance daju točno

    S = J²/(4D) + ∫_I d(α−α_bar)² + ∫_I ||f_perp||²,
    Q_cost = J²/(4D) + ∫_I d(α−α_bar)².

Nema pretpostavke stalnog predznaka α. Negativan J ne postaje pozitivan zato što je njegova kvadratna cijena velika. Jednakost u prvoj ogradi nastaje samo kad je f=α_bar v skoro svugdje na I, uključujući f=0 na d=0. Za D=0 S može biti pozitivan ali ne može nastati pozitivan δ. Ovo je egzaktna projekcija, ne novi fizikalni mehanizam. Za NS05 asimptotski ∫|e|→0 duž fiksne glatke putanje, dovoljno je univerzalno isključiti nužan budžet za prolaz 0.1→0.2 (uz strogi asimptotski margin). Odgovarajuća uniformna gornja ograda za S,D,L nije izvedena. Samo prepisivanje kvadrata nije zatvaranje regularnosti.

## Arhiva i kriterij uspjeha

NS04 stress04.json čuva skalarne gap,damping,high_signed,diss,remote,P,t za istu putanju. Replay uzima b=P_{≥Q}u iz NS04, bez UV reza (isti NS07 kvadrat vrijedi s b umjesto ℓ). Budući da m=0 za |ξ|<Q≤K/4, R_out=0, d=gap, l=damping, j=high_signed+diss. Iz prethodnih pročitanih agregata slabija cijena J²/[4(D+L)] iznosi redom 0.1631529305184, 0.1632923339185, 0.1604938921703 za N96 dt=.01, N96 dt=.005, N128 dt=.01. Uzorci s interpolacijom, ne egzaktne vrijednosti PDE integrala. F nije spremljen u stress04.json, pa stvarni S i ortogonalni gubitak nisu izmjereni. Lokalno izvršeno 80.000 egzaktnih Fraction kontrola, uključujući suprotan predznak i nulti v. Nije neovisna formalna recenzija PDE teorema.

CI registriran za sva tri postojeća NS04 ZIP-a, izvorni ID i SHA-256 zamrznuti. Hash i CRC prije čitanja; ponoviti stare agregate, izdvojiti aktivnu rezervu, Q_cost i varijancu. Provjeriti da Q_cost≥J²/(4D)≥J²/[4(D+L)], identitet varijance te zasebno dt i N. Nema nove DNS evolucije. Ciljana rekonstrukcija potrebna tek za stvarni S i f_perp koji nisu dostupni u tim skalarima. Ne tvrditi uspjeh CI-ja dok se stvarni run i log ne pročitaju. Paralelni DOUBLE-LEDGER01 je druga, enstrofijska bilanca; ovdje se ne proglašava njihov dokazni identitet. Native SAT/MATH/NHC NOT_RUN; H12, EXIT, FT31-I i R³ OPEN.


## Završni CI audit
[Run 49386887790](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49386887790), job 152000238389 SUCCESS. Izvedeno 80.000 racionalnih kontrola; tri stara ulazna ZIP-a prošla SHA-256 i CRC. Izlazni ZIP 16806377672, digest iz Actions metapodataka nije neovisno ponovno hashiran. [Audit](../evidence/RAW-SHELL-NS08/log_review08.json).

| N | dt | D | J | globalna donja ograda | točkasta donja ograda (trapezi) | vremenska varijanca |
|---|---|---|---|---|---|---|
| 96 | 0.01 | 0.023272361 | 0.123238918 | 0.163153091 | 0.169835374 | 0.006682283 |
| 96 | 0.005 | 0.023260274 | 0.123259533 | 0.163292494 | 0.169860261 | 0.006567766 |
| 128 | 0.01 | 0.023906772 | 0.123885343 | 0.160494047 | 0.167587897 | 0.007093850 |

Povećanje donje ograde zbog vremenske varijance je 4.096%, 4.022%, 4.420%. Max defekt varijance 4.683753385137379e-17; max defekt bilance prolaza 0.00003346678328612629. N96 vremensko profinjenje smanjuje taj defekt na 7.63437614570428e-7. N96→N128 pri istom dt mijenja varijancu za 6.159%; ne uspostavlja kontinuumsku konvergenciju. Ovdje su Q_cost i varijanca trapezne kvadrature na interpoliranim čvorovima, ne intervalno certificirani integrali. F nije bio spremljen, pa stvarni S i prostorni gubitak i dalje nisu poznati. U paralelnom DOUBLE-LEDGER01 oba zbroja enstrofije se slažu, ali neto rast Z' osjetljiv je na prostornu mrežu; to ne zatvara NS08 premisu. Sljedeći cilj NS09: rekonstruirati samo prefiks do .52 za isti overlap ulaz uz točno podudaranje sa starim skalarnim zapisima; spremiti stvarni F i/ili izvorno polje u odabranim checkpointovima, odvojiti radijalnu, međumodalnu i unutarmodalnu neučinkovitost. Nema novog PDF-a ni formalnog proof admissiona. GLOBAL_R3 OPEN.
