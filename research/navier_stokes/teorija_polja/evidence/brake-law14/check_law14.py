from fractions import Fraction as F
# One earlier damping window with total integral log4, then no loss.
# An early input experiences all loss; a late input experiences none.
base=F(1); arrival=F(3); loss=F(1,4)
early=(base+arrival)*loss;late=base*loss+arrival
assert early==1 and late==F(13,4)
# weighted Jensen: early exact, late lower bound = 4*4^(-1/4)=sqrt(8).
assert early==(base+arrival)*loss and late*late>8
# For alpha=5/6 HLS estimate, Young activation thresholds are exact.
assert F(7,6)/(1-F(1,3))==F(7,4)
assert F(5,6)/(1-F(1,2))==F(5,3)
print('LAW14 exact delay-window control: early D=1, late D=13/4; Jensen and exponents PASS')
