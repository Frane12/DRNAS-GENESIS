# GAMMA-APOST29 — referentna H¹ ograda bez opadajućeg analitičkog radijusa
13.12.2026. Nastavak CONT28, odvojen od paralelnih CORE-DYNAMIC-NEAR21–29 i SHARP27-DNS. Neforsirani srednje-nulti periodički NS na [0,2π]³, normalizirani prostorni prosjeci; nedimenzionalne norme za ovu jedinicu duljine. R³ OPEN. Nema tvrdnje o bibliografskoj novosti.

## Izvod iz pune jednadžbe razlike
Neka je p glatka solenoidalna referenca nulte sredine, R=p_t+P_Leray[(p·∇)p]−νΔp, e=u−p, X=||e||_{H¹}, Y²=||∇e||²+||Δe||². Na glatkom prefiksu vrijedi
e_t=νΔe−P_Leray[(p·∇)e+(e·∇)p+(e·∇)e]−R.
Neka g>=sup_x|∇p|_F i H>=sup_x|∇²p|_F. Transport p·∇e i e·∇e poništava se u L² energiji. Gradijentni transport p daje g||∇e||². Član e·∇p daje g||e||²+g||∇e||²+H||e||||∇e||. Dakle ukupno <=(2g+H/2)X². Lerayeva projekcija je kontrakcija koja komutira s derivacijama i ne mijenja skalarne produkte sa solenoidalnim testnim poljem.

Eksplicitna Fourierova ograda: za srednje-nulto e, x=||∇e||, y=||Δe||, y>=x. Broj cijelih valnih vektora u ljusci |k|_∞=m je 24m²+2; slijedi Σ_(0<|k|∞<=m)|k|^-2<=26m i Σ_(|k|∞>m)|k|^-4<=26/m. Cauchy daje ||e||∞<=sqrt(26m)x+sqrt(26/m)y. Uz m=ceil(y/x) i sqrt(26)(sqrt(2)+1)<13 dobivamo ||e||∞<=13 sqrt(xy). Nulti e se rješava zasebno. Preostala nelinearnost u H¹ bilanci ima iznos <=13 x^(3/2)y^(3/2)<=13 X^(3/2)Y^(3/2). Young (maksimizacija u Y) daje <=νY²/2+[27*13^4/(32ν³)]X⁶. Poincaré Y²>=X². Puni rezidual daje X||R||H¹.
Stoga, za X>0 (pri nuli gornja Dini derivacija):
X' <= (2g+H/2−ν/2)X + (27*13^4/(32ν³))X^5 + ||R||H¹.
Ovo je dovoljna a posteriori diferencijalna ograda, ne zatvoreni univerzalni zakon fluida. Ovisi o punom neodrezanom rezidualu i glatkoj referenci. Na T³ konačna H¹ majoranta kroz konačno vrijeme, s glatkom omeđenom referencom, omogućuje standardni lokalni H¹ nastavak; ne treba unaprijed opadajući analitički radijus. Kod referentnog skoka treba dodati njegovu H¹ normu. Za R³ nema automatskog prijenosa ove periodičke konstante niti Poincaréova člana.

## Egzaktni ponovni izračun spremljenih CONT28 prozora
Korišten je lokalni cont28_results.json iz DRNAS_GAMMA_CONT28_Reprodukcija.zip, SHA256 a4526ea0d9f70c356c3f3ab672529de61a36ec2fbeaeb5ddd442f98b72279605. Iz izvornog koda G=A0/rmin+grad+hess, gdje su grad,hess pozitivne apsolutne Fourierove majorante prvog i drugog momenta; hess>=grad jer |k|_1>=1. Zato 2g+H/2 <=5/4*(G−A0/rmin), bez potrebe za ponovnim računanjem skupih konvolucija.
Postavi strop b=10^-6, C=27*13^4/(32ν³), c=C b^4≈5.58432e-14 u normiranim jedinicama. Dok X<=b, nelinearni član <=c X. Za prozor s A=5/4*(G−A0/rmin)−ν/2+c uzmi Aplus=max(A,0), hAplus<16 i
E_window=(1−h Aplus/16)^(-16)*(E_initial+integral_upper ||R||H¹).
Strogo E_window<b daje prvi-prolazni bootstrap na prozoru. Na kraju dodaj restart_jump, zaokruži prema gore na 10^-22 i prenesi u sljedeći korak. Sve tri odluke stroge racionalne. Koristi se raniji provjereni integral reziduala, ne novi PDE pokus. Rezultati (decimalni prikazi):
| kraj t | stari G | novi A | stara prenesena H¹ ograda | nova | smanjenje |
|---:|---:|---:|---:|---:|---:|
| .001 |163.289804|129.980996|3.018926783e-9|2.919126680e-9|3.31%|
| .002 |167.632315|130.557880|1.120399756e-8|1.067867744e-8|4.69%|
| .003 |172.520754|131.137728|2.113687868e-8|1.967272929e-8|6.93%|
Nova majoranta manja je na svim krajevima i ne proturječi ranijim q' certifikatima. Ovdje nije ponovno izvedena zasebna intervalna ograda q' i nije produljen vremenski interval. Stari A0/rmin koristi se isključivo za izdvajanje spremljenog zbroja momenta grad+hess, ne kao premisa nove diferencijalne ograde.

## Reprodukcija (izvršeno lokalno)
Sačuvani JSON otvoriti kao d. Standardna biblioteka, točni razlomci:
```python
import json, hashlib, sys
from pathlib import Path
from fractions import Fraction as F
raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == "a4526ea0d9f70c356c3f3ab672529de61a36ec2fbeaeb5ddd442f98b72279605"
d = json.loads(raw)
def f(x): return F(x["rational"])
def up(x):
    s = 10**22
    return F(-(-x.numerator*s//x.denominator),s)
nu=f(d["nu"]); A0=f(d["A0"]); b=F(1,10**6)
c=F(27*13**4,32)/nu**3*b**4
eps=F(0)
for r in d["records"]:
    h=f(r["h"])
    L=F(5,4)*(f(r["G"])-A0/f(r["rmin"]))-nu/2+c
    assert max(L,0)*h<16
    win=up((1-max(L,0)*h/16)**(-16)*(eps+f(r["integrated_residual"])))
    assert win<b
    eps=up(win+f(r["restart_jump"]))
    assert eps<b and eps<f(r["carried_error"])
    print(float(f(r["t"])+h),float(L),float(eps))
```
Sljedeća obveza: generirati referencu s racionalno ili intervalno provjerenom bržom konvolucijom, koristiti puni rezidual i novu skalarnu majorantu pri nastavku kroz nove prozore, oštriti g prema stvarnoj deformaciji i neovisno ograditi q' i q''. Nema novog native Core izvršavanja, novog DNS-a, PDF revizije ili globalnog dokaza. R³ OPEN.
