"""FIELD-PACKET-CORE01: rational balance obligations for collective turnover.
All rows homogeneous; the pairwise-product variables represent evaluated products,
not unrestricted claims of PDE realizability. No global regularity claim.
"""
import json,sys
def row(a,sense="<="): return {"a":a,"sense":sense,"b":0}
def eq(**a):return row(a,"=")
def le(**a):return row(a)
def node(name,**a):return {"id":name,"after":{},"conclusion":le(**a)}
def open_node(name,after,question):return {"id":name,"after":after,"question":question}
PROVED="IMPLICATION_PROVED"; REFUTED="IMPLICATION_REFUTED"
def proposal(case):
    if case=="margin":
        # g=q', local=L, advective/pressure/viscous/dissipative/residual contributions.
        p=[eq(g=1,L=-1,A=-1,P=-1,V=-1,D=-1,R=-1),
           le(L=1,lp=-1),le(P=1,pp=-1),le(V=1,vp=-1),le(R=1,rp=-1),
           le(A=1,an=1),le(D=1,dn=1),
           *[le(**{x:-1}) for x in ("lp","pp","vp","rp","an","dn","m")],
           le(lp=1,pp=1,vp=1,rp=1,m=1,an=-1,dn=-1)]
        nodes=[node("signed_margin",g=1,m=1),node("global_turnover",g=1),
               node("double_margin_unjustified",g=1,m=2),
               node("local_must_decay",L=1),node("pressure_must_brake",P=1),
               open_node("pde_margin",{"signed_margin":PROVED,"local_must_decay":REFUTED},
                         "Find independently justified time-dependent bounds for each physical contribution, across partitions and smooth NS3D solutions; prove a positive margin before turnover rather than assuming it.")]
        assumptions=["E_i>0; L=sum(E_i/E)q_i'; A,P,V,D,R are contributions to the share-change term, respectively advective, pressure, viscous flux, dissipation and Galerkin residual.",
                     "lp,pp,vp,rp bound corresponding signed terms from above, an,dn are certified lower bounds on braking magnitudes, m>=0 is remaining margin. These are premises, not universal NS inequalities."]
    elif case=="pair":
        # Six unordered pairs for a four-packet partition.
        xs=["x12","x13","x14","x23","x24","x34"];ys=["y12","y13","y14","y23","y24","y34"]
        p=[eq(**{"T":1,**{x:-1 for x in xs}}),eq(**{"D":1,**{y:1 for y in ys}}),
           eq(g=1,L=-1,T=-1,D=-1),
           *[le(**{x:1}) for x in xs],*[le(**{y:-1}) for y in ys]]
        nodes=[node("ordered_transfer",T=1),node("ordered_dissipation",D=1),
               node("combined_redistribution",T=1,D=1),node("redistribution_alone_regularizes",g=1),
               open_node("pde_pair_order",{"combined_redistribution":PROVED,"redistribution_alone_regularizes":REFUTED},
                         "On real NS fields test sign of each (q_i-q_j)J_ij and (q_i-q_j)(d_i-d_j); separate pressure, advection, viscous flux and numerical residual; do not assume pair ordering.")]
        assumptions=["E>0, a_i=E_i/E, d_i=diss_i/E_i; fixed smooth partition of unity.",
                     "J_ij=-J_ji; x_ij=(q_i-q_j)J_ij/E and y_ij=a_i a_j(q_i-q_j)(d_i-d_j). Then transfer T=sum x, dissipation D=-sum y.",
                     "Pair order x<=0 and y>=0 is conditional. All pair products are abstracted to real scalars; no PDE realizability of countermodels."]
    elif case=="counter":
        p=[eq(g=1,L=-1,C=-1),eq(L=1,l1=-1,l2=-1,l3=-1,l4=-1),
           le(g=1,m=1),le(m=-1)]
        nodes=[node("global_nonpositive",g=1),node("all_packets_decay",l1=1),
               node("local_sum_nonpositive",L=1),node("share_term_nonpositive",C=1),
               open_node("pde_local_geometry",{"all_packets_decay":REFUTED},
                         "Quantify dependence of the pair terms on B, G, W and the strain/pressure Hessian, and seek bounds stable under refinement. Abstract models are not PDE counterexamples.")]
        assumptions=["g=L+C; L=sum weighted local rates l_i. A negative global rate does not force local monotonicity.",
                     "m>=0 and g<=-m encode a post-turnover condition; no sign constraint on L,C or individual l_i."]
    else: raise ValueError(case)
    return {"schema_version":"1.0","action":"execute","user_message":"DRNAS FIELD-PACKET-CORE01: kolektivni preokret",
            "summary":"Exact rational balance implications with explicit negative controls.",
            "assumptions":assumptions+["All rows homogeneous. Finite affine implications only. Continuum R3 remains UNKNOWN."],
            "task":{"kind":"research_campaign","objective":"Separate collective turnover margin, ordered redistribution and invalid local inference.","premises":p,"obligations":nodes,"per_trial_seconds":45}}
if __name__=="__main__": print(json.dumps(proposal(sys.argv[1]),indent=2))
