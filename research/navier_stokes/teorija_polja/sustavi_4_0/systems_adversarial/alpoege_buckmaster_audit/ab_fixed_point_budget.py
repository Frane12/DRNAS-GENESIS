"""Necessary arithmetic budget for the stated fixed-point constants, not a
verification of the field-dependent norms. Exact rational bounds for (ii)."""
from fractions import Fraction as Q
import math,json
from pathlib import Path
w=Q('0.78');R=Q('0.0071');rho=Q('0.0002321');M=Q('635.4');x=Q('0.000006452');omegaL=Q('17.4245481');omegaU=Q('17.4245483');piL=Q('3.14159265358979');piU=Q('3.14159265358980');
hL=piL/omegaU;hU=piU/omegaL
mL,mU=1/w+2*hL*M,1/w+2*hU*M
baseL,baseU=4*rho*rho*mL/(R*R),4*rho*rho*mU/(R*R)
capL,capU=(R*R/(4*rho*rho)-mU)/(2*hU),(R*R/(4*rho*rho)-mL)/(2*hL)
h=float(hU);L=1/math.sqrt(2*math.pi)/math.sqrt(2*math.sqrt(float(w)))
capIII=(float(R*R-4*rho*rho*mU)-4*h*float(rho)*(float(x)+2*L*float(rho*R)))/(8*h*float(rho*rho))
result={'base_fraction_interval':[float(baseL),float(baseU)],'remaining_fraction_interval':[float(1-baseU),float(1-baseL)],'beta_plus_inverse_KN_cap_interval':[float(capL),float(capU)],'beta_cap_iii_diagnostic':capIII,'KN_cap_i_diagnostic':1/(2*L*float(R)),'rho':float(rho),'r_inf':float(R),'stated_form_bound':float(M),'status':'exact rational accounting of the stated (ii) budget; iii and i numbers are numerical necessary caps; no field-dependent bounds certified'}
print(json.dumps(result,indent=2));Path('/tmp/abdeliver/ab_fixed_point_budget.json').write_text(json.dumps(result,indent=2))
