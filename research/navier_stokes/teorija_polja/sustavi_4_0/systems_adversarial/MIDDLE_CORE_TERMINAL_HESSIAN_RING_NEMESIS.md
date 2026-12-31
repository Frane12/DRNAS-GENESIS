# NEMESIS — nemaskirani potpuni Hessianov rad i prostorni prstenovi

**NUMERIČKI REFINE, nije dokaz grane A. GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.** [Analitički CORE i nova fizička meta](MIDDLE_CORE_TERMINAL_HESSIAN_RING_AND_POISSON_SOURCE_GATE.md). [Izvršeni program](pressure_triad/nemesis_hessian_signed_rings.py), [sirovi rezultati](pressure_triad/nemesis_hessian_signed_rings.jsonl). Kod commit 383fa928c7a96c86b6a35aaf4c3bf9d370ae5009, blob 4d0246924a90d99377a9c89e717a5bec677bdf16, SHA256 ff974a72038ed09da99b9f00150611fe4307316081759a17e180c7f1965676ae. Rezultati commit 80617d9b51c0abcf405caf94c0e8dd807dbae348, blob e1900de3930539a57be8808081ca940fe80d5162, SHA256 1b357dc7a44da06bffb6db356a1162a13f203c0011ee13274279380811664696. Obje datoteke ponovno dohvaćene i byte-identical izvršenima.

## 1. Fourierov znak i raspored indeksa

Reproduciran test (D) iz privitka na 10 polja N19/N25 s maksimalnim ostatkom 2.600665600929011e−17; signed work raspon −.00112793782867 do +.000545954403121. Neovisnih dodatnih 14 polja N15/N23, drugi RNG, asimetrični tensor, oba rasporeda prve divergencije, solenoidalan heat dodatak, isti glatki prsten u svim kontrakcijama. Maks. simbol row 1.3878e−17, column 1.3905e−17, nestali solenoidalan dio 1.9161e−17, potpisani rad 2.4286e−17, filtrirani rad 5.6379e−18. Raspon signed work −.0113512 do +.0122378. Ovo je algebra zadana tenzora, ne matrični transport.

## 2. Stvarni puni potpis, ne prethodni pozitivni selektor

Ponovno ista 3D periodička šestmodna NS konfiguracija, ν=.01, R0=42, stvarni spremljeni drift i adjungirana RK4 transpozicija. D=[0,.125], D'=[.125,.25] disjunktni primatelji, **cijela obnova** bez visokog reza i pozitivnog σ selektora, cijeli nemaskirani g, direktno zadržana oba vremenska dobna ruba [.025,.15]. To je diskretna realizacija nemaskirane alternative (C),(D), ne ranijeg jakosno maskiranog testa. Vrijeme do .25; nijedna kontrola ne dosegne 2R0=84. Repovi r≥.125 i r≥.1875 su stvarni odsječci **izvornog vremena**, ne novih rekorda ili ponovne simulacije.

| N | dt | pomak | čvorovi | Z(.25) | puna obnova | direktno | zajednički | r≥.125 | r≥.1875 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|0.0125|0|21|7.073669e+1|-1.945551e-6|7.538544e-2|7.538350e-2|1.776440e-2|1.830538e-3|
|3|0.00625|0|41|7.073691e+1|-2.044228e-6|7.535422e-2|7.535217e-2|1.767189e-2|1.760148e-3|
|4|0.00625|0|41|7.225976e+1|-2.842592e-6|8.509943e-2|8.509659e-2|2.146163e-2|2.241858e-3|
|3|0.0125|0.37|21|7.073669e+1|-1.945551e-6|7.538544e-2|7.538350e-2|1.776440e-2|1.830538e-3|

Obnova je negativna na sve četiri kontrole; direktni rad pozitivan. Točan raw RK4 tlak iz stvarnog w/B neovisno daje obnovni rad −1.9518724350e−6, −2.04586033852e−6, −2.84466933883e−6 na prvim trima kontrolama. Rekonstruirana diskretna konvolucija i raw izvor nisu poistovjećeni. Na zadnja dva repa nema renewal rada jer svi njegovi primatelji završavaju .125, što je egzaktna uzročnost. N3 pomak .37 u nemaskiranom izračunu reproducira sve radove i prstenove do približno 6e−17. N3 dt/2→N4 promjena zajedničkog rada +12.93%; **prostorni REFINE**.

## 3. Stvarni prostorni prsten, različit od σ

Jedinstveni W=ℳΞ; puni signed rad g·Ξ, H:W i Parseval na istom realnom prostornom rezu. Zbroj svih nenultih prstenova do punog rada egzaktan u diskretnoj kvadraturi. N3 dt=.0125 **apsolutni** prstenovi m=−1,0,1,2 daju [.0275292256652,.0499997435693,−.00214467017245,−8.0374e−7]. U odnosu na dijagnostičku konačnu skalu Z(.25)/ν²≈707366.86 isti stvarni glatki relativni prstenovi m=−21,−20,−19,−18 imaju [.005556991872,.052771115317,.017588399635,−.000533011505]. Na N4 dt=.00625 s referencom ≈722597.64:
 
| relativni m | zajednički signed rad |
|---:|---:|
|−21|.00653139434218|
|−20|.05773587269504|
|−19|.02154538171477|
|−18|−.000716006498886|
|−17|−5.38388572937e−8|

Najviši zastupljeni prsten negativan na sve četiri kontrole, ali **sve zastupljene frekvencije daleko ispod teorijskog m≈0**: N3 kmax≈5.196, N4 kmax≈6.928 (u istim periodičkim jedinicama). R_end nije stvarni R_n na dovršenom rekordu! Ne smije se zaključiti da je (B), (Q) ili prirodni završni prsten empirijski opovrgnut ili potvrđen. To nije σ prsten.

Zatvaranja: stvarni Hessian (D) max6.66e−16; ring sum4.44e−16; izostavljeni solenoidalni heat M-null2.0e−18; forward/adjoint4.16e−17; sva tri mjesta u rezultatima. Ove su diskretne algebarske provjere, ne PDE certifikat. Ranija maskirana pozitivna selekcija, egzaktna 20 udvostručenja, pozitivan/negativan točni Taylor, svi FAIL/REFINE ostaju. **Zaključak:** potpisani prostorni prstenovi mogu imati oba predznaka u istoj povijesti; neovisan stvarni numerički identitet bez serije potpuna rekorda nije zatvaranje A.
