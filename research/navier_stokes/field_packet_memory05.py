"""FIELD-PACKET-MEMORY05: homogeneous affine checks only, not a PDE solver."""
import json,sys
def row(a,s="="): return {"a":a,"sense":s,"b":0}
def eq(**a): return row(a)
def le(**a): return row(a,"<=")
def node(name,**a):return {"id":name,"after":{},"conclusion":le(**a)}
def open_node(name,after,question):return {"id":name,"after":after,"question":question}
P="IMPLICATION_PROVED"; R="IMPLICATION_REFUTED"
def proposal(case):
    if case=="kernel":
        premises=[eq(h=1,s=-1,k=1),le(s=-1),le(k=-1)]
        nodes=[node("upper_sym",h=1,s=-1),node("lower_skew",h=-1,k=-1),
            node("universal_brake",h=1),node("universal_amplification",h=-1),
            node("double_sym_unjustified",h=1,s=-2),
            open_node("pde_memory",{"upper_sym":P,"lower_skew":P,"universal_brake":R,"universal_amplification":R},
             "From actual linearized NS on one base trajectory, derive a time-dependent signed kernel estimate controlling return after t=0. Distinguish modal heat return from material geometry, pressure and nonlinear exchange. Test new projections, phases and held-out initial fields.")]
        # h <= 2s is also valid; stronger incorrect coefficient is h <= s/2.
        nodes[4]=node("half_sym_unjustified",h=2,s=-1)
        assumptions=["Fixed real orthogonal resolved projection and unit resolved probe phi; Q=I-P. L=S+A, S*=S, A*=-A. With initial w=phi, h=K(0,0)=||Q S phi||^2-||Q A phi||^2. s and k denote these squared norms, all variables T^-2. Premises are evaluated products/norms; abstract countermodels alone do not prove NS realizability."]
    elif case=="budget":
        premises=[eq(x1=1,x0=-1,sx=-1,dx=1,c=-1,ex=-1,v=-1),
          eq(y1=1,y0=-1,sy=-1,dy=1,c=1,ey=-1,v=-1),eq(y0=1),
          eq(b=1,sy=-1,ey=-1,v=-1),*[le(**{a:-1}) for a in ("x0","x1","y0","y1","dx","dy")],
          le(v=2,dx=-1,dy=-1),le(v=-2,dx=-1,dy=-1)]
        nodes=[node("return_budget",c=1,dy=1,b=-1),node("return_upper",c=1,b=-1),
          node("total_energy_upper",x1=1,y1=1,x0=-1,y0=-1,sx=-1,sy=-1,ex=-1,ey=-1),
          node("adv_return_always_brakes",c=1),node("all_mixed_cancel",ex=1,ey=1,v=2),
          open_node("pde_signed_work",{"return_budget":P,"total_energy_upper":P,"adv_return_always_brakes":R},
           "Derive a non-tautological estimate of B=Sy+Ey+V from actual NS dynamics, with explicit work/shape coupling, projection variation, viscosity, and boundary terms; retain sign-changing return and initial complement. Do not equate perturbation energy with base kinetic energy.")]
        assumptions=["Integrate on one regular time interval, x=P w,y=Q w, X=||x||^2/2,Y=||y||^2/2. Initially Y0=0. Sx,Sy are self strain works; ex,ey mixed strain works; c is signed skew-advection work into X, opposite into Y; v is signed mixed diffusion work entering both; Dx,Dy self viscous dissipation. All variables have energy units. 2|v|<=Dx+Dy by Cauchy. These scalar premises are exact integrated balances for a fixed orthogonal projection (skew c can also include base rotation if mixed symmetric strain is defined accordingly)."]
    else: raise ValueError(case)
    return {"schema_version":"1.0","action":"execute","user_message":"DRNAS FIELD-PACKET-MEMORY05: kernel and signed work",
      "summary":"Check conditional implications and falsify overstrong feedback signs.",
      "assumptions":assumptions+["Finite homogeneous affine checks only. Continuous R3 global regularity UNKNOWN. No admission of new formulas without independent NS validation."],
      "task":{"kind":"research_campaign","objective":"Separate instantaneous projected-memory coefficient, signed return budget, and real material feedback.","premises":premises,"obligations":nodes,"per_trial_seconds":45}}
if __name__=="__main__":print(json.dumps(proposal(sys.argv[1]),indent=2))
