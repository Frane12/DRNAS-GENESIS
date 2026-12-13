# GAMMA-CONT28 — obnovljena referenca i prenošenje pune H¹ pogreške
13.12.2026. Nastavak FULL27, isti TURN24 početni podatak, ista ν=307194167423129/40651259904000000. Neforsirani srednje-nulti periodički T³=[0,2π]³, normalizirane norme, K=2, B=||u||₂²/2, W=clip((|k|²−4)/12,0,1). Opća R³ regularnost OPEN.

## Lokalna egzistencija i puni rezidual
Na svježem glatkom prefiksu primjenjuje se FULL27 analitički argument uniforman po Galerkinovu rezu. U ovoj dopuni uzima se A(t)=Σ exp(r(t)|k|₁)|û_k|₂, r0=1/2, A0 racionalna gornja ograda A(0) iz exp(x)≤(1−x/16)^(-16) za 0≤x<16 i racionalnih gornjih kvadratnih korijena. r(t)=r0−(A0+1)t, pa iz A'≤(A+r')D slijedi A≤A0. Za svaki zatvoreni interval s r>0 slijedi kompaktno glatko rješenje i jedinstvenost kao u FULL27. A0≈27.93508407763845; nominalni kraj analitičke ograde ≈.01728006 nije certificirani kraj predznaka q'. ||u||∞≤A0 i ||∇u||∞,F≤A0/r_min, jer x exp(-x)≤1. Racionalna mreža gornjeg zaokruživanja 10^-22.

Na svakom koraku referentni polinom p_n(s)=Σ_{j=0}³ p_j s^j dobiva se rekurzijom p_(j+1)≈[νΔp_j+Σ_{i=0}^j N(p_i,p_(j-i))]/(j+1). Referentni koeficijenti se rijede ako |p_j(k)|₁ h^j<10^-10 i racionalno zaokružuju, uz očuvanje solenoidalnosti i realnosti. Puni rezidual R_n=p'_n−νΔp_n−N(p_n,p_n) računa se BEZ spektralnog odrezivanja, u svih sedam koeficijenata. Niske rezidualne potencije više se ne pretpostavljaju nula: svako rijedenje i zaokruživanje ulazi u rezidual. H¹ je normirana nedimenzionalna norma za odabranu duljinu. Nema zamrzavanja dinamičkog gama koeficijenta; predznak se računa iz punog NS funkcionala q'.

Neka e_n>=||u(t_n)−p_n(0)||_{H¹}, G_n=A0/r_min+sup||∇p_n||∞,F+sup||∇²p_n||∞,F (referentne norme omeđene apsolutnim Fourierovim momentima). Iz pune jednadžbe razlike i H¹ energetske procjene slijedi
||u(t_n+s)−p_n(s)||_{H¹}≤exp(G_n h)[e_n+Σ_{i=0}^6 ||R_(n,i)||_{H¹,upper} s^(i+1)/(i+1)].
Koristi se racionalni faktor (1−G_n h/16)^(-16) za G_n h<16. Na spoju se dodaje egzaktno ograđena H¹ norma skoka između p_n(h) i novog racionalnog središta; nema resetiranja e_n. Analitički radijus također se ne resetira.

## Kontrola predznaka
Za q(p)=F_p/B_p, polinom H=F'_p B_p−F_p B'_p daje q'_path=H/B_p². Računaju se gornja i donja granica H na cijelom prozoru iz znakova polinomskih koeficijenata, kao i Bmin>0. Razlika od q'_NS(p) omeđena je ||p||₂||R||₂/Bmin. Za puni q'_NS(u) upotrebljava se H¹ ograda i razlika brojnikā/nazivnikā iz FULL27 s konstantnom gornjom pogreškom cijelog prozora. Na prvom prozoru e_0=0, pa se pogreška može ograditi kao C1 s, a doprinos reziduala kao R0+Cs. Time se čuva mali pozitivni početni intercept bez oduzimanja maksimalne buduće pogreške na t=0. Svi predznaci i ograde u kodu koriste razlomke.

## Izvršeni rezultati
Lokalno pokrenuto --steps 5 --h 1/1000 --tol 1/10000000000. Vremenski limit zaustavio je pokušaj nakon 3 završena prozora; prozori 4 i 5 nisu certificirani. Tri dovršena prozora imaju strogo pozitivne racionalne donje ograde.
| kraj | H¹ prenesena pogreška (gornja, približno) | q' (donja, približno) | integral norme reziduala (gornja) |
|---|---:|---:|---:|
| .001 | 3.018926783e-9 | 2.978112641e-7 | 2.561960140e-9 |
| .002 | 1.120399757e-8 | .0014910569997 | 6.447523500e-9 |
| .003 | 2.113687868e-8 | .0029960887427 | 6.566892314e-9 |

Na prvom prozoru q'≥2.97811264e-7+1.49978352 s (decimalni približni prikaz egzaktnih koeficijenata). Na kraju .003 referentno q≈.08684156594072753, pogreška q≤2.194234e-8; konzervativni ukupni prirast od početka >6.81e-6 (stroga racionalna ograda >.00000681). Analitički radijus tada ≥.413194747767. Racionalna središta imaju 12, 288, 350 i završnih 430 modova. Rijedenje je uvećalo pogrešku prvog prozora u odnosu na FULL27, ali tri prozora svejedno certificiraju rast. Rezidualni koeficijent R2 ima H¹ normu oko 7.5–8, a R0 nakon obnove oko 1.7–1.9e-6; njihov utjecaj ulazi u integral. Nema novog native Core testa, neovisne početne obitelji, globalnog certifikata, dokazanog obrata ni R³ adaptera.

## Reprodukcija
Iz evidence/CORE-GAMMA-CONT28: python cont28.py --steps 3 --h 1/1000 --tol 1/10000000000. Koristi sibling FULL27 / PROP25 / INTERVAL23 i TURN24 candidate.json. Skripta Git blob dcf0e32215201a682253c74ed8548d8b26cca6f1, SHA256 3b37e88cf0a9232dadd46f6c6a15ab23a3146f03321a59b6c9d69c83b76b5483. Izvršeni izlaz (tri prozora) SHA256 a4526ea0d9f70c356c3f3ab672529de61a36ec2fbeaeb5ddd442f98b72279605. Puni JSON lokalno; kod na GitHubu; kumulativni PDF nije mijenjan. Sljedeće: smanjiti cijenu racionalne konvolucije i birati rijedenje prema integriranoj H¹ cijeni (ne prema broju modova), s odvojenim budžetom reziduala i prenesene pogreške, te produljiti stvarni certifikat prema obratima. Nema dokaznog admissiona.
