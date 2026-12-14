# DRNAS CORE · RELATIONS37

14. prosinca 2026. · Puni Fourierov rezidual · Periodični torus

**Istezanje vrtloga dalo je pozitivan ukupni doprinos, a viskoznost je uklonila više enstrofije nego što je istezanje proizvelo.** To slijedi iz izračunatih ograda za H05 na 192 moda do $T=6{,}25$ i H12 na 320 modova do $T=175/288$. Na oba kraja pao je i energijom ponderirani srednji kvadrat valnog broja. H12 ostaje otvoren iza provjerenog dijela. Zaključak pretpostavlja ispravnost kontinuirane usporedbe iz prethodna dva koraka.

[Jednadžbe i relacije](EQUATIONS.md) · [Izvod ograda](BOUNDS.md) · [Rezultati, razlomci i kontrolni zbrojevi](results.json) · [Četiri proračuna](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232067928) · [Egzaktne provjere](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49232318719)

## Što ostaje u jezgri

Polje je zadano iznosom $m=\|u\|_2^2=2E$ i jediničnim oblikom $w=u/\sqrt m$. Oblik čuva faze i smjerove. Za srednji kvadrat valnog broja $\rho=Z/E$ i njegovu spektralnu varijancu $W=\|Au\|_2^2/m-\rho^2$ vrijedi

$$
E'=-2\nu Z,\qquad
Z'=P-\nu\|Au\|_2^2,\qquad
\rho'=2(P/m-\nu W).
$$

$P=\int\omega^\top S\omega$ je predznačena proizvodnja enstrofije. Na svakoj skali važan je njezin odnos prema pripadnom viskoznom gubitku. Primjer s četiri vala pokazuje zašto sami iznosi modalnih energija ne određuju predznak. Za $\nu=1/4$ promjena predznaka jednog vala mijenja $\rho'$ s $5/32$ na $-11/32$ dok je $Z'$ u oba slučaja negativan.

## Što se može zaključiti uz pogrešku reference

Primijenjena je ista vremenska particija od 128 dijelova i isti izvorni skup modova po konfiguraciji kao u [ADAPT36](../RAW-STRAIN-ADAPT36/README.md). Svaki izračun najprije mora ponoviti isti SHA-256 prethodnog rezultata. Novi korak zahvaća fizikalne veličine izvedene iz te provjere.

Na svakom kraju $T$ ispituju se tri stroge relacije od početnog trenutka do tog kraja. Traži se istodobno $\mathcal P(T)=\int_0^T P(t)\,dt>0$, $Z(T)<Z(0)$ i $\rho(T)<\rho(0)$. Donja ograda za $\mathcal P$ koristi konstantni pomak $Z-\lambda E$. Nepomaknuta provjera koristi samo $\lambda=0$.

| Konfiguracija | Obuhvaćenih krajeva od 128 | Pozitivna donja ograda bez pomaka | Sve tri relacije s pomakom |
|---|---:|---:|---:|
| H05, 128 modova | 128 | 54 | 74 |
| H05, 192 moda | 128 | 117 | **128** |
| H12, 240 modova | 12 | 0 | **12** |
| H12, 320 modova | 14 | 13 | **14** |

Na H05 sa 128 modova završni interval za ukupnu proizvodnju uključuje nulu. Na 192 moda predznak je određen. Na H12 s 320 modova donja ograda na 14. kraju prelazi s približno −0,001849 na +0,006882. U tom slučaju poboljšanje proizlazi iz obrade istih ograda pogreške.

### Krajnji intervali na dvjema bogatijim referencama

Decimalne granice u tablici zaokružene su prema van. Početne vrijednosti prikazane su približno.

| Veličina | H05, 192 moda | H12, 320 modova |
|---|---:|---:|
| Vrijeme T | 6,25 | 175/288 ≈ 0,60764 |
| Početna enstrofija | 0,039506 | 0,705215 |
| Završna enstrofija | 0,0050147 do 0,0062211 | 0,48253 do 0,51775 |
| Početni Z/E | 12,68689 | 48,00196 |
| Završni Z/E | 4,68896 do 5,65128 | 44,22587 do 46,08175 |
| Ukupna proizvodnja | 0,0001842 do 0,0024879 | 0,0068821 do 0,0371577 |
| Udio nadoknađenog viskoznog gubitka | 0,53–6,96 % | 2,99–16,55 % |

Udio je omjer $\mathcal P(T)/(\nu\int_0^T\|Au\|_2^2dt)$. Vrijednosti se odnose na različite ulaze i trajanja. Pozitivan integral dopušta trenutke negativne proizvodnje. Usporedba s početkom dopušta lokalni porast enstrofije. Ovim pokusom nije produljena potvrda H12. Ranija podjela skalarnih koraka do 15,75 izvornih podintervala nije uključena u ovaj račun fizikalnih veličina.

## Provjera i ponavljanje

Sva četiri ponavljanja i zasebni posao s 31 egzaktnim testnim stanjem završili su uspješno. Za svih pet izlaza potvrđeni su arhivski SHA-256, CRC i jednakost JSON-a s lokalnim izračunom. Na istim vremenima provjereno je 560 presjeka intervala za energiju, enstrofiju, omjer i ukupnu proizvodnju između dviju referenci svakog ulaza. Svi su neprazni. Dodatna provjera odabranih donjih i gornjih ograda ukupne proizvodnje obuhvatila je sedam parova konfiguracije i vremena.

Za ponavljanje iz ovog direktorija koristi se Python 3.12 sa standardnom bibliotekom. Za posljednji korak u prethodnom direktoriju trebaju postojati pripadni izlazi iz ADAPT36, koji se mogu dobiti naredbama u petlji.

~~~bash
python3 identities.py
for case in H05-128 H05-192 H12-240 H12-320
do
  python3 bounds.py "$case"
  python3 ../RAW-STRAIN-ADAPT36/adapt.py "$case"
done
python3 audit37.py H05-128 H05-192 H12-240 H12-320
~~~

[Izvorni kod bilanci](bounds.py) · [Provjera integrala](audit37.py) · [Egzaktni identiteti](identities.py) · [Izlazi egzaktnih testova](identities.json)

Radi se o poznatim slučajevima na normiranom torusu. Kumulativni ciljani rezultat ostaje 6/12, izvorni HOLDOUT33 ostaje 2/12. Za tvrdnju o općem toku na $\mathbb R^3$ nedostaje uniformna kontrola. Sljedeći korak je provjera predznaka na kraćim intervalima $[t_i,t_j]$ uz prijenos pogreške na lijevom rubu. To bi odvojilo razdoblja lokalnog rasta od neto pada od početka.
