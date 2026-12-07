import hashlib
import json
import unittest
from integration.polynomial_audit import audit

x=["var","x"]
y=["var","y"]
w=["var","w"]
energy=["add",["pow",x,2],["pow",y,2]]
def request():
    return {"kind":"symbolic_research","task":{
        "variables":{"x":[0,0,0],"y":[0,0,0],"w":[0,0,-1]},
        "coordinates":["x","y"],
        "field":[["mul",["const",-1],["mul",w,y]],["mul",w,x]],
        "target_dimension":[0,0,0]}}
def check(req, ast):
    a=json.dumps(req).encode()
    b=json.dumps({"invariant_candidates":[{"ast":ast,"lie_derivative":"0"}]}).encode()
    r=audit(a,b)
    assert r["request_sha256"]==hashlib.sha256(a).hexdigest()
    assert r["producer_receipt_sha256"]==hashlib.sha256(b).hexdigest()
    return r["results"][0]

class PolynomialAuditTest(unittest.TestCase):
    def test_rotation(self):
        self.assertEqual(check(request(),energy)["status"],"EXACT_IDENTITY")
    def test_false_producer_claim(self):
        r=check(request(),x)
        self.assertEqual(r["status"],"EXACT_NONIDENTITY")
        self.assertTrue(r["lie_terms"])
    def test_changed_source(self):
        r=request()
        r["task"]["field"][0]=["mul",w,y]
        self.assertEqual(check(r,energy)["status"],"EXACT_NONIDENTITY")
    def test_domain_restriction(self):
        self.assertEqual(check(request(),["div",x,x])["status"],"UNKNOWN")
    def test_units(self):
        r=request()
        r["task"]["variables"]["w"]=[0,0,0]
        self.assertEqual(check(r,energy)["status"],"UNKNOWN")
    def test_constant_not_promoted(self):
        self.assertEqual(check(request(),["const",1])["status"],"UNKNOWN")
    def test_exact_rational(self):
        self.assertEqual(check(request(),["mul",["const","2/3"],energy])["status"],"EXACT_IDENTITY")
    def test_nonconstant_parameters(self):
        r=request()
        r["task"]["coordinates"]=["x","y","w"]
        r["task"]["field"].append(["mul",w,w])
        self.assertEqual(check(r,["mul",w,energy])["status"],"UNKNOWN") # target units mismatch
        del r["task"]["target_dimension"]
        self.assertEqual(check(r,["mul",w,energy])["status"],"EXACT_NONIDENTITY")

if __name__=="__main__":
    unittest.main()
