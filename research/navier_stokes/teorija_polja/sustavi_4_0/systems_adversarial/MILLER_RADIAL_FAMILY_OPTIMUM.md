# DRNAS CORE — koliko još može Miller–trijadno radijalno pooštravanje?

30.12.2026. **Konzervativno certificirana nova dovoljna ograda; globalna regularnost OTVORENA.** Nastavlja CORE_MILLER_TRIAD_RADIAL_AUDIT, isti R³, ν>0, U=||u||²,Z=||∇u||²,A=||Lu||²,Q=UZ, κ=UA/Z². Nema novog funkcionala niti trošenja ¾D₃. Usporedba isključivo s Miller Prop. 2.6 u istoj punoj normalizaciji, ne tvrdnja novosti/optimalnosti u literaturi.

## 1. Radijalna težina ima još jedan slobodni parametar

U prethodnom dokazu B=√3/(32√π), Q_△/ν⁴=2²⁸π²/243; normalizirani radijus r=|k|/√(A/Z), enstrofijska vjerojatnost μ ima E r²=1,E r^-2=κ. Umjesto 1+r²+y²/r² odaberi
    w(r)=a+r²+a² y²/r²,  a>0,y≥0.
E_μ w=a+1+κa²y². Substitucijom r=√a t, ∫r²w^-3 dr=a^-3/2 J(y), s istim prethodno izvedenim J(y)=π(1+5y)/(16(1+2y)^(5/2)). U četvrtoj potenciji Hölder/trijadne konstante to daje
    M(a,y;κ)=(a+1+κa²y²)^6/(64a³) · (1+5y)²/(1+2y)^5.
Stari izbor a=1 upravo prethodni M_y. Odatle nužni prag za Q′≥0:
    Q/Q_△≥27(κ+1)^4/[256κ³ min(1,M(a,y;κ))].
Nema pravdanja promjene definicije; a,y su slobodni parametri pomoćne Hölder težine u istom dokazu. F i cijela stvarna radijalna mjera ostaju isti.

## 2. Nova egzaktno certificirana donja faktorska ograda

Izaberi f=1,01248=101248/100000, a=93134/100000, y=8939/100000. Točni racionalni polinom
    p(κ)=27(κ+1)^4−256 f κ³ M(a,y;κ)
ima stupanj 9. [audit_Miller_radial_family_optimum.mjs](audit_Miller_radial_family_optimum.mjs) stvarno izvršen BigInt računom. Nakon pozitivnog clearing denominator-a, računa se (1+t)^9 p((l+ht)/(1+t)) na osam podintervala [1,5], od kojih najmanji širine 1/32:
    [1,3], [3,13/4], [13/4,105/32], [105/32,53/16],
    [53/16,27/8], [27/8,7/2], [7/2,4], [4,5].
(Način zapisa rezultata skripta uključuje zajedničke denominatore.) Svih 80 transformiranih koeficijenata strogo pozitivni; minimum iz koeficijent/binom omjera daje p(κ)≥0,00146... uniformno na tom kompaktnom intervalu. Za κ≥5 stara nekorigirana radijalna nužnica ≥2187/2000=1,0935>f. 
Dakle postoji stroga uniformna margina u četvrtoj potenciji omjera UP/[νZ²(κ+1)] na Q≤fQ_△ (kao prethodni dokaz §3). Stoga Q′≤−νε Z² za ε>0, invarijantnost bazena s rubom jednakosti, ∫Z² konačan, a standardna enstrofijska diferencijalna ograda daje H¹ glatki nastavak. Nije pretpostavljeno glatko preživljavanje.
**Novi dovoljni prag:**
    Q/ν⁴ ≤ (101248/100000) (2²⁸π²/243)
          ≈ 11.038.747,6045.
Millerov citirani Q_M/ν⁴=27648π⁴≈2.693.166,55, omjer ≈4,09879872. Raniji DRNAS prag 11.000.806,27 (f=1,009) ostaje povijesni certifikat. Ovo je dodatnih 0,3449 % na već postojećem strogom pragu. Algebraički certifikat je izvršen; ovo nije vanjska recenzija.

## 3. Koliko još može ići SAMO ova obitelj težina?

Možemo ograditi gornji domet, ne samo numerički tražiti bolju decimalu. Za fiksni y minimizacija M po a ima jedinstveni minimum iz
    a−1+3κ a² y²=0 ⇒ a=2/(1+√(1+12κy²)).
Za y>0, derivacija log M u tom optimumu ima znak od
    (1−a)(1+7y)−15 a y²,
pa stacionarni y zadovoljava a=(1+7y)/(1+7y+15y²), tj.
    κ_c(y)=5(1+7y+15y²)/(1+7y)².
κ_c strogo pada od 5 do 75/49 (derivacija ima znak −7−19y). Za fiksni κ₀=33/10 između tih vrijednosti, optimized log M prvo pada, zatim raste (a opada s κ; znak derivacije je znak κ−κ_c(y)). Dakle jedinstveni pozitivni stacionarni y je GLOBALNI minimum, ne lokalno Gaussovo fitanje. 
Njegov korijen točno zadovoljava
    (49κ₀−75)y²+(14κ₀−35)y+κ₀−5=0.
Egzaktne racionalne ograde y∈[0,08961640,0,08961641] provjerene. Monotona intervalna ograda za a, te pozitivni factors u M daju gornju ogradu optimalnog nužnog praga pri κ₀ <1,012482 Q_△. Svaki uniformni prag dobiven ISKLJUČIVO iz ove optimizirane dvoparametarske radijalne obitelji mora biti ≤ tog broja (čak i ako a,y biramo odvojeno po κ).
Dakle **strogi bracket** za najbolji uniformni faktor koji ova familija sama može dati:
    1,01248 ≤ f_best ≤ 1,012482.
To je okvir između približno 11.038.747,6 i 11.038.769,4 u jedinicama ν⁴. Numerička optimizacija u κ,a,y daje približno 1,01248097 (κ≈3,3023), ali za dokaz koristimo samo certificirane granice. 
Zaključak: gotovo smo došli do plafona ove TEŽINE, ne do plafona mogućeg NS kriterija. Značajniji daljnji napredak mora donijeti novu zajedničku geometrijsku/radijalnu kariku ili strožu kontrolu stvarnog nelinearnog rada, npr. neuzimanje nezavisnih maksimalnih kutova kroz sve trijade. Nema opće matematičke gornje granice koliko bilo koja druga metoda smije proširiti dovoljno područje.

**Globalna regularnost ostaje OTVORENA.** ¾D₃ netaknuto.
