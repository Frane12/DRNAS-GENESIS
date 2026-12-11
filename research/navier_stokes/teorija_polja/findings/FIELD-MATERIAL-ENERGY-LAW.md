# FIELD — materijalni prostorno-vremenski energetski zakon

11.12.2026. Nastavak [FIELD-ENERGY-LIFECYCLE-T8](FIELD-ENERGY-LIFECYCLE-T8.md). Egzaktni identiteti za dovoljno glatka nestlačiva NS polja jedinične gustoće, bez sile, u periodičkoj domeni ili uz odgovarajuću integrabilnost i rubne uvjete. Ne radi se o zatvorenoj reduciranoj dinamici ili dokazu regularnosti.

## 1. Materijalne oznake i kumulativni tok

Neka a(x,t) zadovoljava D_t a=0, V_s(t)={a<s}, s fiksna materijalna oznaka. Za regularne zatvorene razinske granice (ili glatke advectirane volumene), e=|u|²/2, fizički stres T=-p Id+2ν S, S=(∇u+∇u^T)/2. D_t e=div(Tu)-2ν|S|². Definiramo H(s,t)=∫_{V_s(t)}e, L(s,t)=2ν∫_{V_s(t)}|S|², Q(s,t)=-∫_{∂V_s(t)}u·Tn (pozitivno prema van). Tada ∂_t H=-Q-L. Za ljusku materijalnih oznaka s1<s2: E'=Q(s1)-Q(s2)-[L(s2)-L(s1)]. Nema umjetne advekcijske razmjene preko materijalne granice. Zbroj unutarnjih tokova se poništava. E i Q u određenom inercijskom okviru; Q na zatvorenoj granici ne ovisi o aditivnoj tlačnoj konstanti.

Integriranjem Q(s) dt=H(s,t0)-H(s,T)-∫L(s,t)dt ≤ H(s,t0). To je ograda POTPISANOG kumulativnog neto izvoza iz unutarnjeg skupa, ne zbroja pozitivnih tokova niti ukupnog prometa. Obrnuti tok može ponovno napajati unutarnji skup. Za kontinuiranu regularnu oznaku, gustoća energije ε=∂_s H, gustoća disipacije d=∂_s L: ∂_t ε+∂_s Q=-d (distribucijski kad treba). Nema zatvorenog konstitutivnog zakona Q=Q(ε): tlak i geometrija cijelog polja određuju tok. Pritisak zadovoljava -Δp=∂_i u_j ∂_j u_i, nelokalno; nema dokazane konačne brzine fronta.

## 2. Odvojiti gibanje paketa od unutarnje dinamike

Za materijalni paket V, stalne mase m=|V|, U=∫_V u/m i K=1/2∫_V|u-U|², E=m|U|²/2+K. Iz pune NS jednadžbe i Reynoldsova transporta: mU'=∫∂V Tn; K'=∫∂V (u-U)·Tn-2ν∫V|S|². Ovaj unutarnji račun je Galilejevski invarijantan i razlikuje unutarnje smirivanje od usporavanja središta paketa. Pri zajedničkoj plohi i F_ij=∫_Σ T n_i, zbroj dvaju unutarnjih radova je (U_j-U_i)·F_ij, a zbroj radova gibanja središta suprotan. Nije jedinstven samostalni prijenos između unutarnjih energija. Tlačna kalibracija otvorene plohe može promijeniti pojedinačne radove; zatvorena bilanca ostaje invarijantna. Za trenutačni K'>0 ili <0 treba kontrolirati potpisani granični rad, ne samo ukupnu E.

## 3. Egzaktna negativna kontrola ponovnog napajanja

Na T³ stranice 2π, u=(f(y,t),0,0), p=const, f=e^(-τ)cos y-2e^(-4τ)cos2y+2e^(-9τ)cos3y, τ=νt. Advekcija je egzaktno nula, divergencija nula, jednadžba je f_t=ν f_yy. Materijalni pojas |y|≤.1 ostaje isti pojas; E po jedinici poprečne površine je 1/2 ∫f²dy. J=2ν f(.1)f_y(.1), D=ν∫ f_y²dy, E'=J-D, gradijentna dekompozicija (u ovom smiku fizički stres daje isti račun). Globalna energija opada. Lokalno E prvo pada, zatim raste, pa opet pada. Tako ni pozitivna viskoznost ni prvi neto izvoz ne znače nepovratno smirivanje određenog paketa.

Stvarno izvršena analitička evaluacija u binary64, bez DNS. Vrijednosti za τ=0,.2,.4,.7,1.2: E=.0964147617289,.00626747598051,.0103638321311,.0143311386787,.00808736314926. Uzorkovani J/ν: -2.03911729972,-.00887039930318,.0291568986576,-.00341137111021,-.0133661708897. Numerički korijeni E' približno τ=.215312516194933,.663346808272222, nisu intervalno certificirani. Maksimalni apsolutni defekt dE/dτ-(J-D)/ν na 1001 točki u [0,2]: 1.34e-15. Reproducirati preko c=(1,-2,2) exp(-m²τ), m=1,2,3; C_ij=1/2[g(i-j)+g(i+j)], S_ij=1/2[g(i-j)-g(i+j)], g(k)=2 sin(.1 k)/k za k≠0, g(0)=.2. E=c^TCc/2; D/ν=(mc)^TS(mc); J/ν=-2(c·cos(.1m))(mc·sin(.1m)); dE/dτ=-(m²c)^TCc. Predznaci se također mogu zaključiti iz eksplicitnih formula; kontrola je periodička, ne konačnoenergijski R³ primjer.

## 4. Daljnja sistemska meta

Razdvojiti pozitivni i negativni tok Q u vremenu, pratiti omjer ponovnog uvoza prema nepovratnoj disipaciji i unutarnju energiju K. Potpisani budžet je zatvoren identitet, ali ne ograničava broj ponovnih predaja ili maksimum gradijenta. Potrebna je nova PDE ograda kritičnih koncentracija i/ili kontrola prijenosa kroz sve materijalne granice. T8 predznaci i obrat još traže neovisnu prostornu, vremensku i čestičnu konvergenciju. Nema novog DNS, native Core, promjene runtimea ili automatike, niti dokaza opće R³ regularnosti.