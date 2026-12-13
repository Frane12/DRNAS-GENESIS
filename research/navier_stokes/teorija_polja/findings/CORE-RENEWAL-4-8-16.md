# CORE-RENEWAL-4-8-16 · Ponovno napajanje repa na istoj putanji

13. prosinca 2026. · [Tablica osam simulacija](../evidence/CORE-RENEWAL-4-8-16/result.csv) · [Arhiva dokaza i podataka](../evidence/CORE-RENEWAL-4-8-16/DRNAS_CORE_ponovno_napajanje.zip) · [Provjera](../evidence/CORE-RENEWAL-4-8-16/verify.py)

**Ishod pokusa.** U svih 278 povezanih nizova s punim viskoznim prozorima potpisani skalirani rad bio je pozitivan i strogo se smanjivao kroz oba prijelaza. Nizovi se preklapaju. Osam konfiguracija uključuje ponavljanja istih početnih polja na drugim mrežama i koracima.

## Što smo mjerili

Za periodički nestlačivi 3D Navier–Stokes bez vanjske sile na kocki $[0,2\pi]^3$ koristimo prostorni prosjek. Za cijeli rep $b_L=P_{\ge L}u$ definiramo $F_L=\|b_L\|_2^2/2$ i $J_L=\langle b_L,-\mathbb P(u\cdot\nabla)u\rangle$. Lerayeva projekcija uklanja gradijent tlaka. Testiranjem s $b_L$ dobiva se $F'_L=J_L-\nu\|\nabla b_L\|_2^2$. Iz $\|\nabla b_L\|_2^2\ge 2L^2F_L$ i integrirajućeg faktora slijedi

$$
\frac{L F_L(t)}{\nu^2}\le e^{-2\nu L^2(t-s)}\frac{L F_L(s)}{\nu^2}+A_L(s,t),\qquad
A_L(s,t)=\frac{L}{\nu^2}\int_s^t e^{-2\nu L^2(t-r)}J_L(r)\,dr.
$$

Redom za $L=4,8,16$ uzimamo trajanja $\alpha/(\nu L^2)$. Svaki sljedeći prozor počinje kad prethodni završi, bez ponovnog pokretanja polja. Bilježimo prijenos kroz rez. Ovim testom ne utvrđujemo identitet pojedinog prostornog paketa.

| Dio viskoznog vremena $\alpha$ | Nizovi | Pozitivni i strogo silazni |
|---:|---:|---:|
| 0,2 | 1 790 | 1 790 |
| 0,4 | 1 412 | 1 412 |
| 0,6 | 1 034 | 1 034 |
| 0,8 | 656 | 656 |
| 1,0 | 278 | 278 |
| **Ukupno** | **5 170** | **5 170** |

Za $\alpha=1$ najveći su omjeri $A_8/A_4=0{,}01747$ i $A_{16}/A_8=0{,}0008702$ uz zaokruživanje. Na mreži $80^3$ pri $\nu=0{,}2$ prvi slijed daje $136{,}10054\to2{,}26922\to0{,}00193519$. Zasebni maksimumi iz svih prozora na svakoj skali iznose 136,10054, 8,84014 i 0,03275558. Ti maksimumi ne moraju pripadati istom nizu.

## Numerička provjera i ograničenja

- Fourier–Galerkin, strogi rez $3\max_i |k_i|<n$, RK4, dvostruka preciznost. Početna energija 18, nosač ispod 4, sjemenke 17 i 93, jedna inverzija predznaka. Mreže $48^3$, $64^3$, $80^3$, viskoznosti 0,2 i 0,4. Trajanje $1{,}5/(16\nu)$ uz 160 ili 320 koraka po vremenu $1/(16\nu)$.
- Na istom polju za sjeme 17, pozitivan predznak i $\nu=0{,}2$, maksimum $A_{16}$ pri $\alpha=1$ na tri mreže iznosi 0,027418, 0,032766 i 0,032756. Mreža $48^3$ podcjenjuje taj maksimum za oko 16 % u odnosu na $64^3$. Razlika između $64^3$ i $80^3$ je oko 0,032 %. Prepolovljenje vremenskog koraka na $64^3$ mijenja ga za oko 0,008 %. Najkraći prozor na skali 16 ima samo dva koraka u grubljoj vremenskoj diskretizaciji.
- Za izlaz $L=2K$ trajanje $1/(\nu K^2)$ odgovara $\alpha=4$. Zasebni maksimumi za taj dulji prozor su u stupcima `max_long_R8` i `max_long_R16`. Na $80^3$ iznose 5,45787 i 0,0374435. Ovi prozori nisu u gornjoj tablici.
- Za nelinearnost $B(u)=\mathbb P(u\times\operatorname{curl}u)$ pri provjeri derivacije $J_L$ korišteno je razlaganje FEEDBACK15. Za težine $|k|^{2r}$ s $r=0,1$ najveća razlika dvaju zapisa derivacije podijeljena s $1+|J'_L|$ iznosi manje od $8\cdot10^{-14}$. To je provjera algebre, bez ovjere pogreške prema kontinuiranom rješenju.
- U [PACKET-MIN12](PACKET-MIN11-13-INTEGRATED-AUDIT.md) zabilježen je rast druge veličine, kritične memorije pozitivnog dijela rada na pojasu. Ovdje pratimo potpisani rad cijelog repa na uzastopnim prozorima. Raniji nalaz i dalje vrijedi u svom opsegu.

## Što je CORE provjerio

Za svaku putanju s $\alpha=1$ izvorni CORE na konačnom zapisu nalazi barem jedan pozitivan niz (8 SAT) i isključuje postojanje pozitivnog niza koji ni na jednom prijelazu ne pada (8 UNSAT). Svih 16 modela ili dokaza ponovno je provjereno s `runtime/core/verify.py`. Strogo opadanje na oba prijelaza potvrđeno je zasebnim prebrojavanjem. Za kraće prozore korišteno je samo prebrojavanje. Certifikati se odnose na diskretne usporedbe u CNF-u.

Zasebni [modul R3-STRAIN-TAIL16](https://github.com/Frane12/DRNAS-GENESIS/blob/caf7cc66cadb8f38f200778c413c341d4a1d4da1/research/challenges/ns_sat_strain_tail16.py) za 10 početnih polja i šest odabira parametra po polju prihvatio je 34 ograde viška deformacije, opovrgnuo 8 i ostavio 18 neodlučenih. Vrijedi za početni trenutak. Jednolikost u vremenu i opća regularnost imaju status **UNKNOWN**. Nema prijenosa u dokaznu memoriju.

**Sljedeći test** treba uključiti početna polja s već prisutnom energijom iznad rezova i provjeriti ovisnost o trenutku početka prozora. Sadašnji ulazi daju prednost grubljim skalama. Osam simulacija ne daje univerzalnu kontrakciju.

## Ponovna provjera

Iz korijena repozitorija pokrenuti `python3 research/navier_stokes/teorija_polja/evidence/CORE-RENEWAL-4-8-16/verify.py`. Skripta koristi samo standardnu biblioteku. Ona provjerava hash arhive i 251 datoteke te ponovno integrira potpisani rad iz vremenskih zapisa. U arhivi su izvorni kod pokusa, dijagnostike, parametri, CNF-ovi, certifikati i upute za ponavljanje s CORE-om. [Manifest](../evidence/CORE-RENEWAL-4-8-16/manifest.json) sadrži identifikatore korištenih izvora.
