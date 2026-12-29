# DRNAS · Dva udvostručenja na istoj putanji

**Smicanje 3D · neforsirani 3DNS na torusu · numerički pokus**

[Referentne vrijednosti](reference.json) · [Jednadžba i tangenta](jni/flow.hpp) · [Hvatanje rekorda](jni/records.hpp) · [Neovisni račun](audit.py) · [Usporedba](compare.py)

U [istraživanju MIX160](../predikcija_160) nedostajala su tri cjelovita stanja na uzastopnim pragovima. Ovdje postavljamo novi pokus s drugom početnom brzinom. Za 0 ≤ t ≤ 4 na [0,2π)³ i ν = 0,004 uzimamo

~~~
u(0) = (sin y + 0,12 cos z,  0,12 sin z,  cos x + 0,12 cos y).
~~~

Polje ima nultu sredinu i divergenciju. Z je prostorna sredina |∇u|², Z₀ = 1,0216. Početno je Z′ = −0,0081728. Snimamo cijelo zadržano Fourierovo polje brzine i tlaka na početku te pri prvim numerički zabilježenim dosezima 2Z₀ i 4Z₀. Sva tri smjera i sve komponente imaju punu nelinearnu evoluciju. Zaštićenih ¾D₃ ostaje netaknuto.

![Rast Z, prijenos energije, udio uz rub reza i odstupanje dviju formula](dva_rekorda.png)

## Što nose ista dva para modova

Na 96³ parovi ±(1,2,0) i ±(1,−2,0) pri 2Z₀ primaju po 0,03616391, a pri 4Z₀ predaju po 0,03707376 po jedinici vremena. To su trenutačni nelinearni doprinosi energiji E = ‖u‖²/2. Predznak se mijenja u svih šest izračuna. Dva para imaju jednake iznose do pogreške računa i ne broje se kao nezavisni pokusi.

| Mreža | Korak | t pri 2Z₀ | t pri 4Z₀ | Najveći udio Z uz rub (%) | Maks. razlika dvaju W |
|---|---|---:|---:|---:|---:|
| 32³ | CFL | 2,07199917 | 3,74627468 | 2,1200 | 9,60·10⁻⁶ |
| 48³ | CFL | 2,07199613 | 3,74486485 | 0,3963 | 4,16·10⁻⁶ |
| 48³ | CFL / 2 | 2,07199534 | 3,74485993 | 0,3963 | 1,01·10⁻⁶ |
| 64³ | CFL | 2,07199570 | 3,74481199 | 0,03606 | 2,10·10⁻⁶ |
| 64³ | CFL / 2 | 2,07199515 | 3,74481033 | 0,03606 | 5,12·10⁻⁷ |
| 96³ | CFL | 2,07199524 | 3,74480990 | 0,001009 | 9,43·10⁻⁷ |

## Zakrivljenost, tlak i cijena po etapama

Pišemo L = −Δ, N = −P div(u⊗u) i f = N − νLu. Zakrivljenost je Z″ = 2⟨Lf,f⟩ + 2⟨Lu,DN[f]−νLf⟩. Na zadržanom prostoru Q₄ = 2⟨LN,N⟩ + 2⟨Lu,DN[N]⟩. Na 96³ između dva dosega Q₄ raste od 0,52110 do 0,71771, dok Z″ pada od 0,39967 do 0,06125. RMS vremenske derivacije tlaka raste od 0,05027 do 0,07259. Samo povećanje kvartičnog doprinosa stoga ne predviđa predznak promjene zakrivljenosti. Na kraju pokusa Z″ je −0,02712.

Za ulaz x, izlaz y i trajanje h rastavljamo y = g + v, gdje je g = exp(−νhL)x. U tablici je svaka etapa prikazana zasebno. Treći član 2⟨Lg,v⟩ je potpisana interferencija. A = ∫‖N‖²dt je akcija nelinearne reakcije. U zadnjem stupcu vrednujemo [ogradu preko luka](../predikcija_160/predikcija.tex) iz krajnjih polja.

| Etapa na 96³ | Z(g) | Z(v) | Interferencija | Z(y) | A, trapezi | Izraz za donju ogradu A |
|---|---:|---:|---:|---:|---:|---:|
| Z₀ do 2Z₀ | 1,004806 | 1,845095 | −0,806700 | 2,043200 | 0,515565 | 0,418417 |
| 2Z₀ do 4Z₀ | 1,946327 | 2,400135 | −0,260062 | 4,086400 | 0,421654 | 0,256595 |

Na disjunktnim etapama zbroj procjena akcije je 0,937219, a numerička vrijednost zbroja izraza za donju ogradu 0,675012. Ta se akcija razlikuje od fizičkog gubitka energije ν∫Z dt. Izračun ne daje gornju ogradu ukupne akcije kroz proizvoljno dug niz regeneracija.

## Provjera rada iz tri presjeka

Na istom pojasu M za obje etape označimo uzastopna polja a, x, b i trajanja D, H. Pišemo J = Re⟨x,(x−a)/D − (b−x)/H⟩ i q = (‖x−a‖²/D + ‖b−x‖²/H)/2. Za šator ψ kroz 0,1,0, R = N−2νLu i F = Re⟨u_M,N_M⟩ provjeravamo

~~~
W₃ = J − q + ν(srednja Z_M desno − srednja Z_M lijevo) + ∫ψ ‖R_M‖² dt
Wₜ = ∫ψ(2ν Z′_M − F′ + ‖R_M‖²) dt.
~~~

Identitet slijedi iz F = E′_M + νZ_M integracijom po dijelovima. Pri 4 ≤ |k| < 8 na 96³ dobivamo −0,00209046549 i −0,00209050708. Oba su računa negativna na svim mrežama. Za ovaj izraz i fiksne pojaseve pretpostavka pozitivnosti svakog pojedinog doprinosa nema numeričku potporu. Ovdje se ne testira opća tvrdnja za drugačije reskalirane pojaseve na ℝ³.

## Kako ponoviti

Potreban je Linux s g++, curl, sha256sum, zip, Python 3.10+ i NumPy 2.0+. Skripta koristi privremeni direktorij, preuzima [pocketfft s licencom u zaglavlju](https://github.com/mreineck/pocketfft/blob/2b80f5e8f323e5c5f5aa8f4f579265d9c364728d/pocketfft_hdronly.h) ako lokalno nedostaje i provjerava SHA-256. Izračuni u tablici izvedeni su na Linuxu, FP64 na CPU-u. Android aplikacija DRNAS Rekordi 1.0 koristi istu jezgru. Ovo je novi niz, odvojen od MAC simulacija DRNAS Fluid 1.7.1.

~~~
bash reproduce.sh quick
bash reproduce.sh all
python3 audit.py moj_izvoz.zip
~~~

Brza provjera izvodi čistu difuziju, NEMESIS ± uz ν = 35/5631 i Smicanje 3D na 32³. Početne vrijednosti Z″ za fazni par su 4425750980653/754654231800 ± 9. Puna provjera dodaje preostalih pet pokusa. NumPy zasebno računa div(u⊗u), tlak, tangentu i pojaseve iz polja. C++ koristi u × curl u. Dvije formule za W dijele vremenske zapise, a provjera na spremljenim poljima ne predstavlja nezavisnu integraciju cijele putanje.

Koristimo SSPRK3, kubični Galerkinov rez K = floor((N−1)/3), 3K < N. Rub označava max |kᵢ| ≥ 0,8 K. Osnovni korak je minimum od 0,045, 0,79/(K maxₓ Σ|uᵢ|) i 0,4/(νK²). Prvi prihvaćeni prijelaz praga sužava se 16 polovljenja iz iste lijeve točke. Vremena označavaju desni rub numeričkog intervala. Unutar ranijih koraka moguć je neopaženi prijelaz i povratak.

Rezultati opisuju konačne diskretizacije na torusu. Ovdje nema intervalskog certifikata za punu PDE, dokaza regularnosti ni dokaza sloma.
