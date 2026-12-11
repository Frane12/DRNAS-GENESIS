# FT28 — tangentni pilot globalne enstrofije (11.12.2026.)

Polazište: README main, sinteza 2.8; polazna sinteza 2.6 S4–S5. Ovo je novi samostalni kratki periodički pilot, ne dokaz globalne regularnosti niti potvrda materijalnog lokalnog obrata. Ne mijenja otvorene PR-ove #345–349 i #351.

## Egzaktan izvod

Za glatko neforsirano nestlačivo polje na trodimenzionalnom torusu [0,2π]^3, uz normaliziranu L2 normu, P Lerayev projektor, ω=curl u, V=P(u×ω)+νΔu=∂t u. Tada W=∂t V=P(V×ω+u×curl V)+νΔV. Za Z=||ω||²/2, F=Z′, vrijedi

- F=⟨curl u,curl V⟩.
- F′=||curl V||²+⟨curl u,curl W⟩.
- Z(t+h)=Z(t)+hF(t)+h² F′(t)/2+O(h³) uz potrebnu vremensku glatkoću.
- F(t+h)=F(t)+hF′(t)+O(h²).

Tlak je uključen kroz Lerayevu projekciju, ne izostavljen. Ovo je Eulerova globalna dijagnostika, ne paketna materijalna stopa D_t log|ω|. Izvod vrijedi i za konzistentni konačni Fourier-Galerkinov sustav s njegovom projekcijom. Predikcija koristi samo početno polje; buduće snimke služe isključivo za evaluaciju. Ako F·F′<0, -F/F′ je lokalna linearizirana procjena vremena obrata, ne jamstvo da obrat postoji. Bez ograde ostatka ne smije se proglasiti predviđenim događajem.

## Neovisni lokalni pokus

Puna nelinearna periodička NS, Fourier-Galerkin 2/3 rez (strogi |k_i|<N/3), RK4, dva neovisna glatka slučajna početna polja s početnim modovima |k_i|≤3, ||u0||₂=1. Pokrenute kombinacije (N, dt): (16,.004), (24,.002), (24,.001), (32,.002), za oba slučaja. N=16 ne sadrži sve početne kvadratne produktne modove pa njegova početna zakrivljenost odstupa; N=24 i 32 daju jednaku početnu zakrivljenost do zaokruživanja. Ovo nije kontinuumski dokaz konvergencije.

| ν; seed | Z0 | F0 | F′0 na 24³ i 32³ |
|---|---:|---:|---:|
| .02; 17 | 5.7955603766 | -3.2804843419 | 25.0847849530 |
| .08; 29 | 5.9107634396 | -14.0919558438 | 61.8328137302 |

Referentna 32³ putanja, dt=.002:

| ν | t | Z DNS | Z linearno | Z kvadratno | F DNS | F linearno |
|---|---:|---:|---:|---:|---:|---:|
| .02 | .02 | 5.734822039 | 5.729950690 | 5.734967647 | -2.800517573 | -2.778788643 |
| .02 | .04 | 5.683261268 | 5.664341003 | 5.684408831 | -2.362327086 | -2.277092944 |
| .02 | .08 | 5.604460643 | 5.533121629 | 5.613392941 | -1.602886081 | -1.273701546 |
| .08 | .02 | 5.640559713 | 5.628924323 | 5.641290885 | -12.962984476 | -12.855299569 |
| .08 | .04 | 5.391006267 | 5.347085206 | 5.396551457 | -12.020007326 | -11.618643295 |
| .08 | .08 | 4.941176486 | 4.783406972 | 4.981271976 | -10.551014680 | -9.145330745 |

Na t=.08 razlika Z između 24³ i 32³ iznosi .000253763 i .000122309. Prepolovljenje dt na 24³ mijenja Z za manje od 4e-11 na uzorkovanim vremenima. Kvadratna prognoza Z poboljšava linearnu u svih šest usporedbi na 32³, no relativna pogreška prognoze F na t=.08 iznosi oko 20.5% odnosno 13.3%. Niti jedan obrat nije opažen unutar t≤.08. Stoga ne tvrdimo da predviđamo stvarni obrat niti da ovaj model vrijedi za proizvoljne početne podatke, R³ ili singularnost.

## Reprodukcija (Python 3, numpy, scipy)

```python
import numpy as np
from scipy.fft import fftn, ifftn

def run(n,dt,nu,seed):
    k=np.fft.fftfreq(n,1/n)
    K=np.array(np.meshgrid(k,k,k,indexing='ij'))
    k2=np.sum(K*K,axis=0)
    safe=np.where(k2==0,1,k2)
    mask=np.max(abs(K),axis=0)<n/3
    def ft(x): return fftn(x,axes=(-3,-2,-1),workers=1)/n**3
    def inv(x): return (ifftn(x,axes=(-3,-2,-1),workers=1)*n**3).real
    def proj(x): return (x-K*np.sum(K*x,axis=0)/safe)*mask
    def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
    def curl(x): return 1j*cross(K,x)
    rng=np.random.default_rng(seed)
    m=12
    low=rng.normal(size=(3,m,m,m))
    lowh=fftn(low,axes=(-3,-2,-1))/m**3
    idx=np.fft.fftfreq(m,1/m).astype(int)
    U=np.zeros((3,n,n,n),complex)
    for i in range(m):
        for j in range(m):
            for l in range(m):
                if max(abs(idx[i]),abs(idx[j]),abs(idx[l]))<=3:
                    U[:,idx[i]%n,idx[j]%n,idx[l]%n]=lowh[:,i,j,l]
    U=proj(U); U[:,0,0,0]=0
    U/=np.sqrt(np.sum(abs(U)**2))
    def rhs(U):
        return proj(ft(cross(inv(U),inv(curl(U)))))-nu*k2*U
    def tangent(U,V):
        return proj(ft(cross(inv(V),inv(curl(U)))+
                       cross(inv(U),inv(curl(V)))))-nu*k2*V
    def diag(U):
        V=rhs(U); W=tangent(U,V)
        z=.5*np.sum(k2*abs(U)**2)
        f=np.real(np.sum(k2*np.conj(U)*V))
        fp=np.sum(k2*abs(V)**2)+np.real(np.sum(k2*np.conj(U)*W))
        return z,f,fp
    z,f,fp=diag(U); times=[.02,.04,.08]; result=[]
    for i in range(1,round(max(times)/dt)+1):
        a=rhs(U); b=rhs(U+dt*a/2)
        c=rhs(U+dt*b/2); d=rhs(U+dt*c)
        U+=dt*(a+2*b+2*c+d)/6
        if any(abs(i*dt-t)<dt/10 for t in times):
            t=i*dt; zt,ftt,_=diag(U)
            result.append([t,zt,ftt,z+f*t,z+f*t+.5*fp*t*t,f+fp*t])
    return [n,dt,nu,seed,z,f,fp,result]

if __name__=='__main__':
    import json
    for nu,seed in [(.02,17),(.08,29)]:
        for n,dt in [(16,.004),(24,.002),(24,.001),(32,.002)]:
            print(json.dumps(run(n,dt,nu,seed)),flush=True)
```

## Nastavak za CORE i NHC

1. Neovisno provjeriti tangentni izvod i reproducirati svih osam pokretanja; dodati početne uvjete s unaprijed definiranim stvarnim obratima, kriterij predikcije i negativnu kontrolu bez obrata.
2. Razdvojiti globalnu stopu od lokalne materijalne β; za materijalni obrat primijeniti D_t β i pratiti njegovu vremensku evoluciju, eksplicitno razdvojiti tlak, istezanje i viskoznost.
3. Ispitati adaptivni horizont temeljen na nezavisnoj ogradi ostatka Taylorove formule i lokalnoj geometriji; veće mreže i domenska provjera prije R³ tvrdnji.
4. U sintezu 2.8+ uključiti izvod kao egzaktan identitet te pilot kao ograničen numerički rezultat nakon neovisne revizije. Ne povećavati verziju PDF-a samo zbog preliminarnog pilota.

Status: lokalni račun izvršen; neovisna Core/NHC/CI verifikacija još nije izvršena. Globalna regularnost otvorena.
