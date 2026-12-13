# SHARP28 — dva dinamička praga i fazna uvjetovanost
13.12.2026. Nastavak [SHARP27-DNS](SHARP27_DNS.md). Egzaktni identiteti + periodičke numeričke kontrole, ne R³ certifikat.

## Izvod
Uz definicije glatkog donora iz SHARP27: R=Σ(|k|²−19K²/16)V_g|û|²≥0, λ=dνK², d=19/8, Z=<u,V_g u>/2, J=<V_g u,N(u)>, P=J−νR=Z'+λZ. Za R>0, ν>0, Z>0 definiraj C=J/(νR), C_rast=1+dK²Z/R. Tada Z'=νR(C−C_rast). C≤1 daje P≤0 i Z'<0; 1<C<C_rast daje P>0 i Z'<0; C=C_rast daje Z'=0; C>C_rast daje Z'>0. Z je potpisana spektralna kvadratna veličina, ne energija pojedinog fizičkog vrtloga. Za R=0 ne dijeliti; koristiti izvorni identitet. Za Z≤0 prethodna klasifikacija poretka pragova ne vrijedi.
Za fiksno u, J>0, ν_P=J/R i ν_Z=J/(R+dK²Z)<ν_P daju pragove pozitivnog P i Z'; to nisu pragovi tijekom promjene u s viskoznošću. U=√(2E)>0, Re_K=U/(νK), Γ=KJ/(UR): C=Re_K Γ egzaktno. J ima dimenziju L²/T³, R 1/T², λ 1/T, Z L²/T²; C, Γ bezdimenzijski. N je kvadratičan, J kubičan, R i Z kvadratični; C(au)=a C(u) za realni a≠0, C_rast(au)=C_rast(u). Posebno u→−u čuva energiju, R, Z i mijenja predznak J; fazno nesvjesna ograda ne određuje signed rad. Γ nije dokazan kao univerzalno ograničen.
Integrirajući faktor: Z(t)=exp(−λ(t−s))Z(s)+∫_s^t exp(−λ(t−r))νR(r)(C(r)−1)dr, konst. ν,K. Otvorena apriorna kontrola pozitivnog impulsa kroz obnove; ne pretpostaviti budući C ili R. C je dijagnostika, ne zatvoren prediktor.

## Arhivski replay
SHARP27 survey.csv (96 redaka), trajectories.csv + finer_trajectories.csv (71 jedinstveni uzorak po case,N,nu,dt,t; zadržan prvi kod ponavljanja), ukupno 167, svi Z,R>0. P>0 u 42, Z'>0 u 37; pet P>0 uz Z'<0: seed2622 ν=.0001 t=0 (C=1.564742, C_rast=2.073362), aniso seed2602 ν=.01 N48 t=.06,.08,.10,.12. Predznaci obaju identiteta 167/167, algebraička kontrola istog RHS, ne neovisni forecast; uzorci korelirani. Iso seed2600 N80 ν=.001 t=0→.06: E=1→.9934652363, J=.00405891865→.334218 (oko 82×), R=11.60928→18.10783 (1.56×), C=.349627→18.45710, prag rasta 2.11361→1.79174. Prostorna konvergencija ograničena prema SHARP27.

## Nove fazne kontrole
48 početnih stanja (6 seedova × 8), N=48, periodički puni dealiased RHS, ν=.0001. U svakom paru ±k koeficijent pomnožen jediničnim kompleksnim faznim faktorom i konjugatom; čuva solenoidalnost, modalnu energiju, polarizaciju i heličnost. 26 C≤1, 9 1<C<C_rast, 13 C>C_rast. Pri ν=.001, 25 pozitivnih J / 23 negativna; svi isti predznaci J i pri .0001. Maks. relativna promjena E,R,Z,F,B 4.4408921e-16; kontrola −u na 6 polja daje |J(−u)+J(u)|=0 u izračunu; amplitude a=.5,2,4 daju max |C(au)−aC(u)|=0 u izračunu, ν=.001. To su diskretne kontrole na početnom trenutku, ne nove vremenske integracije. Primjer seed2600, modifikacije i=2 i i=1 (indeks od nule), E=1, R=11.609277674997237, Z=.0850541265039062; C=−2.92998719756,+4.61275886902, C_rast=2.11361168115; Z'=−.00585525398643,+.00290132936546. Ista spektralna energija, suprotni razvoj Z.

## Reprodukcija
Iz korisniku dostavljenog DRNAS_SHARP27_3DNS_reprodukcija.zip, u direktoriju uz dns.py (SHA256 6bd87b3a1051ab016c310dce286932fb204c6e7c210a65329de6eaa922dea2ec), izvrši OPENBLAS_NUM_THREADS=1 python s ovim kodom; ne prepisivati arhivske rezultate.
```python
import numpy as np
from dns import DNS, random_modes
D=DNS(48,.0001)
rng=np.random.default_rng(20261213)
counts=np.zeros(3,int)
for seed in range(2600,2606):
    kind=['iso','helical','aniso'][(seed-2600)%3]
    modes=random_modes(seed,kind)
    for i in range(8):
        phase={}
        for k,v in modes.items():
            if k>(0,0,0):
                z=np.exp(1j*rng.uniform(-np.pi,np.pi))
                phase[k]=v*z
                phase[tuple(-x for x in k)]=(v*z).conj()
        q=D.diag(D.init(phase))
        C=q['g_J']/(D.nu*q['g_R'])
        Cgrow=1+152*q['g_Z']/q['g_R']
        counts[0 if C<=1 else 1 if C<=Cgrow else 2]+=1
        print(seed,i,C,Cgrow,q['g_Zdot'])
print(counts)
```
Arhivska klasifikacija: za svaki red izračunaj C=g_J/(nu*g_R), Cgrow=1+152*g_Z/g_R i usporedi C>1 s g_P>0 i C>Cgrow s g_Zdot>0. Novi zapis ne prepisuje SHARP27 ni druge paralelne nalaze. HEAD prije upisa 20f2f9ca56ea4b9006490b761eff9355086038ef. Nema novog PDF-a, native CORE dispatcha, novog vremenskog DNS-a ili dokaza globalne regularnosti.
