# Actual material three-factor moment split: intensity, orientation, strain
2027-01-01. Independent audit after Codex main d5c1f5d10b8c829ad7a3fa2910913dcc18e9614a. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## 1. Why the distinction matters
Codex's SIMULTANO_3D now correctly separates aggregate weights m_i=2Z_i and weighted mean strain μ_i; these weights can change because either vorticity magnitude or orientation changes. To distinguish these mechanisms, use the same material labels (not the later peak label). The following split is exact for any smooth genuine NS trace; it is not a new independent energy cost.

At a nonzero vortex on a simple spectrum let m=|ω|², ξ=ω/|ω|, a_i=ξᵀΠ_iξ, λ_i the corresponding S eigenvalue. Then P_i=m a_i λ_i, Q_i=m a_i λ_i². At two samples use x=m, y=a_i, z=λ_i (or λ_i²). For any two endpoints, define bars as endpoint arithmetic means and Δ as signed differences. Exact symmetric decomposition:

 Δ(xyz) = Δx (ȳ z̄ + Δy Δz/12)
        + Δy (x̄ z̄ + Δx Δz/12)
        + Δz (x̄ ȳ + Δx Δy/12).

Expansion: all terms with one increment sum to the ordinary endpoint midpoint product rule; the three equal triple corrections sum to ΔxΔyΔz/4. Equivalently average the six possible sequential endpoint replacements. Every physical factor retains its sign and the three cross terms are accounted for once. Sum on actual material labels, and when integrating over a material zone, use initial label volume because det J=1. For a changing Eulerian/moving mask one must add recruitment/flux; this sample does not provide whole-zone averages. At repeated eigenvalues use group projectors; an individual ordered eigenvector is not physical there, and the separate simple-eigenvalue terms must not be extrapolated through collisions. At ω=0 the orientation is undefined, so the amplitude/orientation split is not used. Total P=ω·Sω and Q=|Sω|² are gap-free.

## 2. Causal interpretation, not regression
Full material equations on intervals of simple spectrum, A=∇u, S=sym A, O=skew A, H=∇²p, D=ν∆ω:
 m'=2mα+2ω·D, α=ξ·Sξ,
 ξ'=Sξ−αξ+(I−ξξᵀ)D/√m,
 S'=−S²−O²−H+ν∆S.
 Let w_i=e_i·ξ, λ_i'=e_iᵀS'e_i,
 a_i'=2(λ_i−α)a_i + 2w_i e_i·(I−ξξᵀ)D/√m
       + 2Σ_{j≠i} w_i w_j (e_jᵀS'e_i)/(λ_i−λ_j).
The last term follows by differentiating S e_i=λ_i e_i. Its pair sum is zero, so it only transfers orientation weight; diagonal −S² does not enter it. Full pressure (including trace in λ') and mixed geometric/viscous coupling remain. The three product rates are m'a_iλ_i, m a_i'λ_i, m a_iλ_i'; similarly for Q with λ². No causal inference from endpoint split alone, and no new universal sign or gap estimate. The exact material metric C,W evolution is compatible, not an extra source.

## 3. Independent numerical check (NUMERIČKI)
Input: local_three_axis_excitation/trace_volterra_coefficients.json, N48 irregular periodic flow, ν=.02, same seven material labels, 21 samples 0:.01:.2, full measured pressure history. No new simulation; this is a new postprocessing check. Minimum sampled S gap 0.22806086146948584, min |ω| 3.142250223190511. Eigenvector residual 7.771561172376096e-15; total P closure 1.545430450278218e-13; per-axis product split closure 4.579669976578771e-15. Signed totals below are ordered [magnitude, orientation, strain], not percentage changes. For initial label 0, compression P changes by -2.05264, despite +2.41154 from reduced magnitude; orientation contributes -2.31495 and changing strain -2.14922. For label 3, largest-axis P changes by approximately −6.60 with orientation −6.53906, magnitude +.16045, strain −.21831: the decrease is not explainable by magnitude loss. Results stable under stride two; no claim of continuum convergence.

```json
{
  "rows": 147,
  "min_gap": 0.22806086146948584,
  "min_rho": 3.142250223190511,
  "spectral_residual": 7.771561172376096e-15,
  "production_closure": 1.545430450278218e-13,
  "split_closure": 4.579669976578771e-15,
  "result": [
    {
      "stride": 1,
      "totals": [
        [
          {
            "P": [
              2.411536524105794,
              -2.314950932935551,
              -2.1492232880381152
            ],
            "Q": [
              -3.292279524562626,
              3.0522934237480968,
              5.832106288456323
            ]
          },
          {
            "P": [
              -0.6555853597586861,
              0.3284744776839709,
              2.1257801466987867
            ],
            "Q": [
              -0.2425332939782266,
              0.13844688359730242,
              1.4678712699592613
            ]
          },
          {
            "P": [
              -0.5947256993320966,
              -2.5283716776022414,
              0.006152956767007147
            ],
            "Q": [
              -0.5951298073864051,
              -2.530945253180966,
              0.012677785513131238
            ]
          }
        ],
        [
          {
            "P": [
              0.3769033558612083,
              -1.6375032161927117,
              0.08269534407487501
            ],
            "Q": [
              -0.453455308122264,
              1.974707570605325,
              -0.19926757154117325
            ]
          },
          {
            "P": [
              -0.1877015756888402,
              -0.07171190201733178,
              0.12104061740678206
            ],
            "Q": [
              -0.029748019608202066,
              -0.01128747055320143,
              0.037690087428143566
            ]
          },
          {
            "P": [
              -0.10196784510238611,
              -0.9455770759387333,
              -0.040599640874315814
            ],
            "Q": [
              -0.10683926909281129,
              -0.9912404408652727,
              -0.08542517211735348
            ]
          }
        ],
        [
          {
            "P": [
              2.602847876377088,
              -3.6181747291818915,
              -2.42860179422238
            ],
            "Q": [
              -2.5964088674721633,
              3.298071256245338,
              4.865000719635316
            ]
          },
          {
            "P": [
              0.11485697928550526,
              0.6652931548298365,
              1.0647651607997688
            ],
            "Q": [
              -0.024591764746281074,
              -0.1309153484964048,
              -0.19919838940318357
            ]
          },
          {
            "P": [
              -0.14992856162695936,
              0.024843564061205733,
              -0.024317075159105177
            ],
            "Q": [
              -0.1583177607715445,
              0.028805199556612496,
              -0.05157256127942825
            ]
          }
        ],
        [
          {
            "P": [
              -0.11035218041212354,
              -1.0915201819887,
              -0.40158112472208646
            ],
            "Q": [
              0.15021587297588354,
              1.5269597450431538,
              1.1237957239763339
            ]
          },
          {
            "P": [
              0.11562031633528581,
              2.6989802487121417,
              1.387557384462305
            ],
            "Q": [
              0.047530447979435,
              1.2018958677981957,
              1.1629627003940757
            ]
          },
          {
            "P": [
              0.16044923266773167,
              -6.539055260128478,
              -0.21830924068433719
            ],
            "Q": [
              0.15367443582035498,
              -6.220796337599823,
              -0.4213107920682968
            ]
          }
        ],
        [
          {
            "P": [
              3.519671862002662,
              -3.6718060030040274,
              -1.9000300512942718
            ],
            "Q": [
              -4.499134217876192,
              4.616412137205439,
              4.831273171424559
            ]
          },
          {
            "P": [
              -0.5311397327116698,
              -0.9022713541490396,
              0.5535196127543324
            ],
            "Q": [
              -0.16546634326440832,
              -0.28012195574246185,
              0.35425120559453116
            ]
          },
          {
            "P": [
              -0.22399226037957815,
              0.014631152999039058,
              0.0818249055479161
            ],
            "Q": [
              -0.21476401242833115,
              0.02209820891376755,
              0.15426526928017684
            ]
          }
        ],
        [
          {
            "P": [
              0.7020098131204063,
              -0.08128115752262297,
              -0.8676056908631822
            ],
            "Q": [
              -0.5625630587733852,
              0.05617309030447114,
              1.385197827147573
            ]
          },
          {
            "P": [
              -0.04821377250585633,
              0.7707234529317424,
              0.15697287650813554
            ],
            "Q": [
              -0.013785771707719137,
              0.20964117378359629,
              0.08613785106393032
            ]
          },
          {
            "P": [
              -0.3573818657195067,
              -1.6316079814342237,
              -0.13249404410205745
            ],
            "Q": [
              -0.19453071601696312,
              -0.8857015501813452,
              -0.146606590124575
            ]
          }
        ],
        [
          {
            "P": [
              4.2801937479517616,
              -0.981609120818423,
              -2.838061248720185
            ],
            "Q": [
              -4.822544695492255,
              1.0429948624564391,
              6.3339772170445725
            ]
          },
          {
            "P": [
              -0.3411792230986009,
              0.09915055755141317,
              0.9079999641677344
            ],
            "Q": [
              -0.09870366061888582,
              0.040066831774971175,
              0.4744798101796839
            ]
          },
          {
            "P": [
              -0.5306990441398564,
              -0.9463422690240293,
              0.0035329821749214567
            ],
            "Q": [
              -0.45048822474169015,
              -0.8034847612488807,
              0.006088433572793435
            ]
          }
        ]
      ]
    },
    {
      "stride": 2,
      "totals": [
        [
          {
            "P": [
              2.4109328375042693,
              -2.3149085960612577,
              -2.1486619383108847
            ],
            "Q": [
              -3.291533632518793,
              3.0530408540642746,
              5.830612966096313
            ]
          },
          {
            "P": [
              -0.6555513055128501,
              0.3280722230508756,
              2.1261483470860454
            ],
            "Q": [
              -0.24256273584917276,
              0.13817081087376726,
              1.4681767845537423
            ]
          },
          {
            "P": [
              -0.5948490132814936,
              -2.528457423537355,
              0.006362016651517987
            ],
            "Q": [
              -0.5952933407916852,
              -2.531204049819526,
              0.013100115556971478
            ]
          }
        ],
        [
          {
            "P": [
              0.37681656022662796,
              -1.6374139786847042,
              0.0826929022014479
            ],
            "Q": [
              -0.4533546103762853,
              1.9746020265917,
              -0.19926272527352662
            ]
          },
          {
            "P": [
              -0.18768008838953731,
              -0.07170498082411123,
              0.1210122089142586
            ],
            "Q": [
              -0.029740658942095537,
              -0.011285951530175854,
              0.037681207739011464
            ]
          },
          {
            "P": [
              -0.10202214395204028,
              -0.9455373220242373,
              -0.040585095939157705
            ],
            "Q": [
              -0.10689958580432345,
              -0.9912121448291547,
              -0.08539315144195953
            ]
          }
        ],
        [
          {
            "P": [
              2.6015231575615383,
              -3.6194385753464564,
              -2.426013229242266
            ],
            "Q": [
              -2.595881710161684,
              3.3022556449252756,
              4.8602891736449
            ]
          },
          {
            "P": [
              0.11485504199718043,
              0.6615105128487039,
              1.0685497400692263
            ],
            "Q": [
              -0.024687182202093393,
              -0.13025471131704125,
              -0.19976360912673477
            ]
          },
          {
            "P": [
              -0.14982286195591948,
              0.024712796513830657,
              -0.02429200728276998
            ],
            "Q": [
              -0.1582113382200253,
              0.02864576635887492,
              -0.051519550633209864
            ]
          }
        ],
        [
          {
            "P": [
              -0.11043432269199581,
              -1.0914578022839954,
              -0.40156136214691884
            ],
            "Q": [
              0.15036495515193665,
              1.5268777948973067,
              1.1237285919461277
            ]
          },
          {
            "P": [
              0.11583152234476607,
              2.6972192816728087,
              1.3891071454921575
            ],
            "Q": [
              0.047645575617746384,
              1.2006247530607868,
              1.1641186874931742
            ]
          },
          {
            "P": [
              0.16000665588871263,
              -6.5404630852682555,
              -0.21645883876554023
            ],
            "Q": [
              0.15327535808213097,
              -6.223989267964063,
              -0.4177187839658321
            ]
          }
        ],
        [
          {
            "P": [
              3.519238838872549,
              -3.6716137111973963,
              -1.8997893199707871
            ],
            "Q": [
              -4.49873761103112,
              4.616629338751625,
              4.830659363033302
            ]
          },
          {
            "P": [
              -0.5313608094359937,
              -0.9025776075007297,
              0.5540469428303463
            ],
            "Q": [
              -0.16561396407729306,
              -0.28037140233636315,
              0.35464827300131707
            ]
          },
          {
            "P": [
              -0.22415131322981052,
              0.014729406010837422,
              0.08188570538635005
            ],
            "Q": [
              -0.2148962833896027,
              0.022111015151928405,
              0.15438473400328756
            ]
          }
        ],
        [
          {
            "P": [
              0.7019426640821571,
              -0.08130520614087805,
              -0.867514493206678
            ],
            "Q": [
              -0.5625279071500005,
              0.05626421296070238,
              1.3850715528679571
            ]
          },
          {
            "P": [
              -0.048249755393725544,
              0.770274779227619,
              0.15745753310012822
            ],
            "Q": [
              -0.013793824887005942,
              0.20947686843651503,
              0.08631020959029832
            ]
          },
          {
            "P": [
              -0.35737253990934703,
              -1.6319413205723916,
              -0.13217003077404915
            ],
            "Q": [
              -0.19455770184816806,
              -0.8860335007171404,
              -0.14624765375757465
            ]
          }
        ],
        [
          {
            "P": [
              4.279576804858697,
              -0.9814322365778589,
              -2.8376211898676846
            ],
            "Q": [
              -4.822077026742583,
              1.043309013787642,
              6.333195396963699
            ]
          },
          {
            "P": [
              -0.3412521635020531,
              0.0988756862920014,
              0.9083477758305986
            ],
            "Q": [
              -0.09878381159967617,
              0.03989785337164918,
              0.47472893956379614
            ]
          },
          {
            "P": [
              -0.5307407815266179,
              -0.9463676701373985,
              0.003600120675052258
            ],
            "Q": [
              -0.4505453746423857,
              -0.8035423747690144,
              0.006203196993622945
            ]
          }
        ]
      ]
    }
  ]
}
```

Reproduction: save following JS as audit.js beside trace_volterra_coefficients.json and run node audit.js.
```js
function audit(raw){
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), mv=(A,v)=>A.map(a=>dot(a,v)), tr=A=>A[0].map((_,i)=>A.map(row=>row[i]));
function eig(S){
 let A=S.map(x=>x.slice()),V=[[1,0,0],[0,1,0],[0,0,1]];
 for(let k=0;k<64;k++){
  let p=0,q=1;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)if(Math.abs(A[i][j])>Math.abs(A[p][q])){p=i;q=j;}
  if(Math.abs(A[p][q])<1e-14)break;
  let theta=.5*Math.atan2(2*A[p][q],A[q][q]-A[p][p]),c=Math.cos(theta),s=Math.sin(theta);
  let R=[[1,0,0],[0,1,0],[0,0,1]];R[p][p]=c;R[q][q]=c;R[p][q]=s;R[q][p]=-s;
  const mul=(X,Y)=>X.map(r=>tr(Y).map(y=>dot(r,y)));A=mul(tr(R),mul(A,R));V=mul(V,R);
 }
 return [0,1,2].map(i=>({l:A[i][i],v:V.map(x=>x[i])})).sort((a,b)=>a.l-b.l);
}
let rows=0, gap=Infinity,rho=Infinity, spectral=0, result=[], residual=0, pclosure=0;
const arr=raw.map(r=>r.w.map((w,k)=>{
 let m=dot(w,w), eigs=eig(r.S[k]);rho=Math.min(rho,Math.sqrt(m));gap=Math.min(gap,eigs[1].l-eigs[0].l,eigs[2].l-eigs[1].l);
 const E=eigs.map(({l,v})=>{spectral=Math.max(spectral,...mv(r.S[k],v).map((x,i)=>Math.abs(x-l*v[i])));return {l,m,a:dot(v,w)**2/m};});
 pclosure=Math.max(pclosure,Math.abs(E.reduce((s,e)=>s+e.l*e.m*e.a,0)-dot(w,r.F[k])));rows++;return E;
}));
function split(x,y){
 let d=x.map((v,i)=>y[i]-v),avg=x.map((v,i)=>(y[i]+v)/2);
 return d.map((v,i)=>{let j=(i+1)%3,k=(i+2)%3;return v*(avg[j]*avg[k]+d[j]*d[k]/12);});
}
for(let stride of [1,2]){
 let totals=Array.from({length:7},()=>Array.from({length:3},()=>({P:[0,0,0],Q:[0,0,0]})));
 for(let ti=0;ti+stride<arr.length;ti+=stride)for(let k=0;k<7;k++)for(let i=0;i<3;i++){
  let a=arr[ti][k][i],b=arr[ti+stride][k][i];
  for(let key of ["P","Q"]){
   let x=[a.m,a.a,key==="P"?a.l:a.l*a.l],y=[b.m,b.a,key==="P"?b.l:b.l*b.l];
   let d=split(x,y),exact=y.reduce((s,z)=>s*z,1)-x.reduce((s,z)=>s*z,1);residual=Math.max(residual,Math.abs(exact-d.reduce((s,z)=>s+z,0)));
   d.forEach((v,j)=>totals[k][i][key][j]+=v);
  }
 }
 result.push({stride,totals});
}
return {rows,min_gap:gap,min_rho:rho,spectral_residual:spectral,production_closure:pclosure,split_closure:residual,result};
}
console.log(JSON.stringify(audit(JSON.parse(require('fs').readFileSync('trace_volterra_coefficients.json','utf8'))), null, 2));
```

## 4. Next
Perform this exact split over all volume labels and four physical zones with recruitment separate. The governing source law above distinguishes actual turning from moving strain axes and changing magnitude. Extend with cluster/projector continuity and compare fresh renewal across successive records, including the strongest external candidate, without assuming universal monotonicity or coefficient transfer across fields. Codex's mixed→Taylor–Green comparison already refutes transferring one fitted coefficient across these initial fields (196% error); use actual causal factors instead. No closure of global regularity.
