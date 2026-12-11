"""FIELD-NONLINEAR14: checked homogeneous affine consequences.
The square and residual identities are analytical inputs, not assertions about
PDE realizability of the scalar countermodels. No global proof.
"""
import json,sys
def r(a,s="<="):return {"a":a,"sense":s,"b":0}
def eq(**a):return r(a,"=")
def le(**a):return r(a)
def node(name,**a):return {"id":name,"after":{},"conclusion":le(**a)}
def open_node(name,after,question):return {"id":name,"after":after,"question":question}
P="IMPLICATION_PROVED"; R="IMPLICATION_REFUTED"
def proposal(case):
    if case=="geometry":
        # U=||u||_2; F=||u×omega||²/(2nu U²);
        # S=2nu||R_perp-(u×omega)/(2nu)||²/U²; D=2nu||R_parallel||²/U².
        premises=[eq(g=1,F=-1,S=1,D=1),*[le(**{x:-1}) for x in ("F","S","D")]]
        nodes=[node("parallel_brake",g=1,D=1,F=-1),node("total_upper",g=1,F=-1),
               node("unconditional_decay",g=1),node("double_parallel_unjustified",g=1,D=2,F=-1),
               open_node("pde_alignment",{"parallel_brake":P,"unconditional_decay":R},"Find an independent NS estimate for the signed alignment between R_perp and u cross omega. A small observed angle cosine and the square identity alone do not provide a priori control.")]
        assumptions=["For smooth unforced solenoidal NS on a periodic domain or decaying R3, R=-Delta u-q u; split pointwise parallel/perpendicular to u. q=Z/E, U²=2E.",
                     "g=qprime=F-S-D. F and S and D are nonnegative scaled squared norms; this formal model treats them as nonnegative scalars."]
    elif case=="cancellation":
        # g=A-B-C. A/B positive/negative integral parts of <R_perp,N>/E; C=2nu V.
        premises=[eq(g=1,A=-1,B=1,C=1),*[le(**{x:-1}) for x in ("A","B","C","m")],le(A=1,m=1,B=-1,C=-1)]
        nodes=[node("margin_sufficient",g=1,m=1),node("nonincrease",g=1),
               node("double_margin_unjustified",g=1,m=2),node("positive_part_must_be_below_viscosity",A=1,C=-1),
               node("cancellation_alone_sufficient",A=1,B=-1),
               open_node("pde_margin",{"margin_sufficient":P,"positive_part_must_be_below_viscosity":R},"Derive bounds on signed spatial cancellation and total Rayleigh variance that are stable under refinement. Test independently whether the margin becomes positive before turnover, not merely from measured qprime.")]
        assumptions=["A and B are nonnegative positive/negative spatial contributions to P/E, C=2nu V>=0, m>=0.",
                     "A+m<=B+C is a conditional margin; no universal NS bound is assumed."]
    else: raise ValueError(case)
    return {"schema_version":"1.0","action":"execute","user_message":"DRNAS FIELD-NONLINEAR14: nelinearna proizvodnja i viskozna kocnica",
            "summary":"Exact rational balance implications with explicit negative controls.",
            "assumptions":assumptions+["Only homogeneous affine implications; scalar countermodels are not PDE trajectories."],
            "task":{"kind":"research_campaign","objective":"Separate parallel damping, nonlinear alignment and signed spatial cancellation.","premises":premises,"obligations":nodes,"per_trial_seconds":45}}
if __name__=="__main__": print(json.dumps(proposal(sys.argv[1]),indent=2))
