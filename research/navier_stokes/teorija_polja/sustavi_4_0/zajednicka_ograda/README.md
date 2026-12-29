# DRNAS – lokalni test zajedničke ograde na 3DNS punim poljima

29. 12. 2026. • Neovisni FP64 numerički test, ne intervalski certifikat i ne dokaz globalne regularnosti.

## Definicije i cilj

Iz izvještaja DRNAS_zajednicka_bilanca_3DNS.pdf, str. 3–4, i DRNAS_CORE_audit_3DNS.pdf:
L = -Δ, N = -P div(u⊗u), R = u_t - νLu = N - 2νLu.
A = ∫||R||² dt. Za fiksni pojas M i međusobno disjunktne niže B izvan M:
C + Σ_B (2ν V_B^- - C_B)_+ + J_M ≤ A.
V_B^- = ∫(-Z'_B)_+ dt; Z_B=||∇P_Bu||².
C je egzaktni toplinski minimum iz dva rubna polja, J_M cijena stvarnog u(m) iznad tog minimuma.
Rezerve ¾D₃ nema ni u jednoj računanoj stavci. Ne uvodimo dodatnu silu.

Račun na T³=[0,2π)³, prostorni prosjek. Puna nelinearna evolucija sva tri smjera/komponente,
Lerayeva projekcija u svakoj RK4 fazi. FP64 rFFT, kubni dealiased rez K=floor((N-1)/3).
Neovisni tlačni test rekonstruira fizički tlak iz izravne konvekcije; usporedba s rotacijskim oblikom.
Ograda se primjenjuje na zadržano Galerkinovo polje. Uvrštava se Z'=2<Lu,N-νLu> na svakom prihvaćenom koraku.
Akcije se integriraju trapezima; audit uspoređuje Simpsonove kvadrature i dvije formule za C i J.
Ne zaokružuje se izostavljanjem negativnih članova.

## Rezultati

14 lokalno pokrenutih integracija, 137 punih kontrolnih polja brzine i tlaka,
4731 prihvaćen korak, 1617 trojki vremena, 499615 pretraženih kombinacija
trokoraka i fiksnih radijalnih pojaseva. Pri skenu izostavljeni su numerički trivijalni J_M ≤ 10^-18 A.
Nije pronađen negativan saldo (ni u varijanti (8)). 40797 kombinacija imalo je
dodatni pojasni višak >10^-6 A, u 22393 je i J_M >10^-6 A. Kombinacije nisu nezavisni pokusi.

Najveći LHS/A = 0.9972562582244303 (kasni TG, 48³, M cijeli zadržani spektar);
najmanja relativna preostala rezerva 0.274374%. Tamo U i Z padaju. N64 kontrola
ima najgori omjer 0.9966911642. Najveća relativna razlika trapez/Simpson po
svim intervalima za A iznosi 8.62201e-5, za sumu apsolutnih razlika pojasnih
negativnih dijelova 5.20370e-5; to nisu rigorozne granice pogreške.
Najveći trenutni defekt identiteta ||N_B||²-||R_B||²=2νZ'_B je 1.05e-15,
divergencija 3.37e-16, pogreška tlaka 1.88e-16, razlika J po dvjema formulama
2.12e-16 (apsolutno, u korištenim jedinicama).

## Zajednički aktivan svjedok
u0=(sin z,sin x,cos y+sin x sin y), ν=1/16, s,m,t=0,3,24; M=(2,8], B=(1,2].
Na 32³ dt=.025: A=1.8297938634, C=.2590510222, dodatni višak=.1257042514,
J_M=.1954281847, LHS=.5801834583, A-LHS=1.2496104051,
rho=.1068033884. Na 48³ dt=.05: A=1.8299126718, C=.2590510212,
višak=.1257179941, J_M=.1954283061, LHS=.5801973214.
Na 32³ dt=.05: LHS=.5801973337.
B: 2νV_B^-=.1885672331, C_B=.0628629818 na finijem vremenskom koraku;
pojasni višak je stvarno aktivan, ne numerička podrhtavanja.
Za taj slučaj neovisni audit razdvaja tri nenegativna ostatka: .3836639153,
.4452839703, .4206625195. Zbroj daje 1.2496104051.

## Dva stvarna uzastopna udvostručenja
Po početnom uvjetu iz javnog maina DRNAS-GENESIS commit 45e779e7d2d652e185cf6126b174a1f84f76761a:
u0=(sin y+.12 cos z,.12 sin z,cos x+.12 cos y); ν=.004. Na 64³ dt=.02
Z0=1.0216, Z1=2.0432, Z2=4.0864; vremena 2.0719950974 i 3.7448100327.
Za M=(1,8] A=.9127028384, C=.3520844783, J_M=.3572403785,
višak=0, saldo=.2033779816, ρ=39.14093 %. Za M=(2,8] ρ=4.98165 %,
a za M=(4,8] ρ=1.03905 %. Ovo nije tvrdnja da su te tri proizvoljno birane
periodičke ljuske identične asimptotskom M_j iz dokaza na R³. Prag 20 % iz
CORE-a traži još prosjek X²≤1, e_j→0, sporu strogo rekordnu granu i
beskonačan niz. Nije univerzalna gornja ograda rho na konačnom paru.

## Podrijetlo preostalih putanja
MIX: determinističko slučajno solenoidalno 3D polje seed 20261693, spektralna
omotnica oko k=4 i rms brzina 1 (nije tvrdnja da je to izvorni DRNAS MIX seed profil).
Kasni TG: inicijalno stanje rekonstruirano iz arhive DRNAS_kasni_visoki_pojas.zip,
snap/u_96_2_1024.f64 (MAC oktant 96³, početno vrijeme iz izvornog izvještaja
35.0953855). Refleksija, Fourierov polukorak s plohe, rez i Lerayeva projekcija
na 48³ i 64³, zatim NOVA pseudospektralna putanja t_rel=0..3.84, ν=.002.
Nije egzaktni nastavak izvornog MAC operatora. Arhivirani izvornik se ne mijenja.
MIX i kasni TG imaju značajan rubni udio enstrofije (do 17.74% odnosno 8.04%
na 48³ i 2.29% na 64³), zato služe stres-testu Galerkinove ograde,
ne potvrdi konvergencije kontinuuma. Svjedok T=24 ima prostornu kontrolu do
48³ s rubnim udjelom 1.04e-6.

## Sadržaj i reprodukcija na mainu

Ovaj direktorij nosi solver, audit, sve sažetke i per-run JSON, byte-identično
početno MAC polje, te šest punih kontrolnih presjeka (tri vremena za svaki od dva
glavna svjedoka) i dvije guste izvorne historije. Velika potpuna 138 MB arhiva
nije duplicirana u Git povijesti; ostalih 131 kontrolnih presjeka reproducira
se pokretanjem run.sh. Referentni presjeci su u reference/raw/, a izvorni
numerički sažeci svih 14 pokusa u reference/runs/. Nisu ponovno izračunani
samo za objavu, nego preneseni iz lokalnog pokusa.

Brza neovisna provjera objavljenih kontrolnih presjeka:

```bash
python3 verify_reference.py
```

Pokreni run.sh za reprodukciju svih 14 integracija i kompletne matrice rezultata.
Sljedeći popis out/ odnosi se na generirane datoteke nakon pokretanja.

- work/test.py – samostalni solver i sken; work/audit.py – neovisni račun iz raw polja i historije.
- out/*_fields.npz – svi pohranjeni kontrolni presjeci, puni Fourier u i p, 3 i 1 komponenta;
  shape [times,3,N,N,N/2+1] (u), [times,N,N,N/2+1] (p). Vratiti realna polja
  scipy.fft.irfftn(..., s=(N,N,N), axes=(-3,-2,-1), norm='forward').
- out/*_history.npz – vrijeme prihvaćenih koraka, hist[t,0..5,shell] redom
  Z,U=||u||²,Z',R²,N²,Y=-<R,u>; checks[t] redom tlak rms, div rms,
  |<u,N>|, identitet akcije, rubni udio Z. shell index i = i-1<|k|≤i.
  Nisu pohranjeni puni prostorni presjeci svakoga koraka; račun jest koristio puna polja svakoga koraka.
- out/*_scan.csv – sve netrivijalne kombinacije, s,c,b su indeksi history, lo/hi
  su uključive oznake ljusaka M; B je svaka pojedinačna ljuska niža od M.
- out/*.json – pojedinačni rezultati, uključujući geometrijsku dekompoziciju C na odabranim intervalima.
- summary.csv/json, audit_cases.json – neovisni sažetak i odabrani slučajevi.
- inputs/late_seed.zip – samo byte-identičan izvadak jednoga početnog MAC polja, nije cijela izvorna arhiva.
- run.sh – reprodukcija svih 14 pokusa u svježoj radnoj kopiji. Python 3, numpy >=2, scipy.
- SHA256SUMS – kontrolne sume objavljenih ulaza, koda i referenci; provjera: sha256sum -c SHA256SUMS.

Zaključak: numerički PASS za zajedničku ogradu na testiranim punim Galerkinovim
putanjama, uključujući aktivan dodatni pojasni gubitak i J_M. Nije dokaz univerzalnog
20-postotnog uvjeta ni globalne regularnosti. Gotova ograda slijedi iz kvadratnog
akcijskog rastava; dinamika ulazi u pitanje stvarne veličine ρ i spektralnog momenta,
ne u puku mogućnost provjere korisne bilance.
