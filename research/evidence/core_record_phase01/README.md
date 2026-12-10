# Što ostaje od rasta enstrofije kad se uračunaju faze paketa

Dva glatka periodična početna polja imaju jednake energije u svakom Fourierovu modu, jednaku enstrofiju, palinstrofiju i ukupni tenzor kovarijance vrtložnosti. Pri istoj viskoznosti samo prvo u početnom trenutku probija ispitivanu ogradu rasta. Razliku smo izračunali iz svih rezonantnih trojki. Drugi rezultat je kriterij nastavka rješenja do konačnog vremena koji traži samo ukupni višak rada tri visokofrekvencijska faktora tijekom postavljanja rekorda enstrofije.

[Izvod kriterija i otvorena procjena](KRITERIJ.md) · [Egzaktne fazne promjene](results/phase-twins.json) · [Vremenski nizovi](results/traces.zip)

## Dva polja istog spektra

Na periodičnoj kocki stranice $2\pi$ i volumena $V$ uzimamo $\nu=1/50$, $E=\|u\|_2^2/2$, $Z=\|\omega\|_2^2/2$, $Q=\|\nabla\omega\|_2^2$ i $S=(\nabla u+\nabla u^T)/2$. Uspoređujemo izmjereni rast $Z'=W-\nu Q$ s kandidatom

$$
b(t)Z(t),\qquad b(t)=\tfrac12\sqrt{Z_0/V}\,(Z/Z_0)L,\qquad L=1+\max(0,\log(Z/Z_0)).
$$

Omjer $G=Z'/(bZ)$ prelazi jedinicu kada enstrofija raste brže od ovog praga. Ukupni rad rastezanja je $W=\int\omega^T S\omega$. Efektivni volumen deformacije je $V_4=(\int |S|^2)^2/\int |S|^4$.

| Početno polje | $G(0)$ | $V_4/V$ | Usporedba s pragom |
| --- | ---: | ---: | --- |
| Prostorno koncentrirano polje | 1,479370 | 4,3905 % | rast iznad praga |
| Promijenjene faze istih modova | 0,936867 | 8,5985 % | rast ispod praga |

Prvo polje je konstanta puta rotor potencijala $A(5x)\prod_{j=1}^3[(1+\cos x_j)/2]^2/5$, uz normalizaciju $E/V=309/25$. Svi koeficijenti potencijala zadani su u [konstrukciji polja](../core_record_geometry01/localized.py). Drugo polje dobiva se množenjem svakog vektorskog Fourierova koeficijenta s $-1$ kada $|k_x|\ge5$. Pravilo je jednako na $k$ i $-k$ te čuva realnost i bezdivergentnost. Za svaki $k$ čuva i cijelu matricu $\widehat\omega(k)\widehat\omega(k)^*$, pa je i najbolja globalna os vrtložnosti jednako određena u oba primjera.

**Gdje nastaje razlika?** U rezonantnoj trojci $k+p+q=0$ predznak produkta ovisi o broju promijenjenih faktora. Tri promijenjena faktora nisu moguća jer je $|k_x|\le7$ na potpori, a dva od tri imaju isti predznak i apsolutni zbroj barem 10. Cijelu razliku stoga daju trojke s točno jednim promijenjenim modom. U izvornom polju daju 16,54525 % ukupnog neto rada. Obrat tog doprinosa smanjuje ukupni rad za 33,09050 %. Udio i strogost usporedbi s pragom provjereni su racionalnom aritmetikom. Pravilo za $x$ izabrano je nakon pregleda 12 rezova po trima koordinatama. Svih 12 uključeno je u rezultate. Ovo je eksplicitan primjer ovisnosti prijenosa o fazi.

![Omjer rasta i spektralni rep za dva polja](results/fazni-par.svg)

## Što se dalje dogodi u vremenu

- Na mreži $128^3$ izvorno polje dostiže najveći uzorkovani $G=2{,}2790$ pri $t=0{,}006$. U tom trenutku 0,0254 % palinstrofije nalazi se u dijagnostičkom repu $|k|\ge N/4$. Na $96^3$ dobiva se 2,2790 na istoj vremenskoj točki.
- U polju s promijenjenim fazama $G=1{,}0984$ već pri $t=0{,}001$ na $96^3$. Najveći uzorkovani omjer 1,6023 postiže pri $t=0{,}009$. Različita početna koncentracija stoga mijenja i vrijeme pojave brzog rasta.
- Na $96^3$ i $128^3$ izvorno polje vraća se ispod praga između uzoraka 0,020 i 0,021. Na finijoj mreži tada se u repu nalazi između 32,47 % i 35,86 % palinstrofije. Taj je interval procjena diskretizacije. Početne stroge nejednakosti vrijede za sama glatka početna polja, a kontinuitet jamči da traju i na nekom kratkom vremenskom intervalu.
- Za rad tri radijalno visoka faktora na koncentriranom polju $96^3$, pri $t=0{,}006$, izmjereno je $W_{hhh}/(\nu Q)=15{,}535$. U dijelu visokofrekvencijskog polja s pozitivnim doprinosom determinante predznaku rada nalazi se 82,92 % ukupne kvadratne norme deformacije. Efektivni volumen tog dijela zauzima 2,125 % domene. Radijalni rez određuje ukupna veličina $|k|$. U egzaktnoj faznoj usporedbi rez određuje samo $|k_x|$.

## Veza s pokusom osi i viskoznosti

Na referentnoj putanji s $\nu=0{,}02$, u $t=0{,}10$ na $72^3$ raspodjela enstrofije duž lokalnih svojstvenih osi jest 4,26 %, 88,15 % i 7,59 %. Njihovi pojedinačni doprinosi radu, u jedinicama $\nu Q$, jesu −0,6444, +4,7317 i +0,9670. To su tri lokalne svojstvene osi simetrične deformacije, sortirane od najmanje do najveće svojstvene vrijednosti. U tom uzorku raniji niskofrekvencijski korekcijski član iščezava.

Za referentno početno polje uz $\nu=0{,}02$ i $0{,}005$ prostorna potpisana procjena iz izvoda pokriva svaki uzorkovani rast rekorda do $t=0{,}60$ na mrežama $48^3$ i $72^3$. Pri manjoj viskoznosti udio palinstrofije u repu na $72^3$ doseže približno 50 % na tom intervalu. Egzaktno koncentrirano početno polje pobija prenošenje iste točkaste ograde na sve glatke ulaze.

## Reprodukcija

Rad se oslanja na prethodne [geometrijske provjere](../core_record_geometry01/) i [evoluciju polja i provjeru racionalnih certifikata](../core_return_end01/). Izvršavanje pretpostavlja korijen ovog repozitorija. Numerička jezgra izvornog eksperimenta dostupna je na [fiksiranoj reviziji](https://github.com/Frane12/DRNAS-GENESIS/blob/2ac13e7cf8f7245db5d61a085c19ae18f0e845e0/research/evidence/core_vortex_axis01/run.py).

```bash
p=research/evidence/core_record_phase01
export PYTHONPATH=research/evidence/core_record_geometry01
mkdir -p evidence
python "$p/phase_twin.py" evidence/phase-twins.json
python "$p/initial_volume.py" evidence/initial-volume.json
python "$p/native_phase.py" . research/evidence/core_return_end01/proof.py evidence/native
git show 2ac13e7cf8f7245db5d61a085c19ae18f0e845e0:research/evidence/core_vortex_axis01/run.py > evidence/source.py
python "$p/twin_replay.py" research/evidence/core_return_end01/evolve.py evidence/source.py evidence/twin96 --grid 96
python "$p/volume.py" research/evidence/core_return_end01/evolve.py evidence/source.py evidence/high96 --grid 96 --localized --end .024
```

Arhiva uključuje izvorne tablice i sažetke za obje viskoznosti, tri razlučivosti koncentriranog polja, dvije razlučivosti fazne varijante, radijalnu razdiobu, kontrolni smični tok i racionalne certifikate. Trapezna kvadratura i rekord na uzorkovanim vremenima služe za usporedbu putanja. Analitički kriterij u izvodu koristi sva vremena. DRNAS Core ukupno je provjerio 12 algebarskih implikacija. Osam ih slijedi iz zadanih pretpostavki, a za četiri je vratio racionalni protuprimjer. Svaki je certifikat ponovno provjeren neovisnom racionalnom aritmetikom.
