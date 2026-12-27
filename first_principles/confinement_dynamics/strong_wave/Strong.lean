namespace WCT.Strong
open Lean.Grind
set_option linter.unusedSectionVars false
variable {α : Type} [Field α] [IsCharP α 0]
theorem rotation (a b w x : α) :
 a*(x+w)*(x+w)+b*(x+w) =
 a*x*x+(2*a*w+b)*x+(a*w*w+b*w) := by grind
theorem charge (a b w r : α) :
 w*((2*a*w+b)*r)-r*(a*w*w+b*w)=a*w*w*r := by grind
theorem discriminant (d r x : α) (h : (1+2*d*r)*x=x) :
 2*d*r*x=0 := by grind
theorem slow (x e : α) (h : x*x+2*x=e) : e-2*x=x*x := by grind
theorem bending (p B R : α) (h : R ≠ 0) :
 (B/2)*(2*p*R)*(1/R)*(1/R)=p*B/R := by
 grind
end WCT.Strong
#print axioms WCT.Strong.rotation
#print axioms WCT.Strong.charge
#print axioms WCT.Strong.discriminant
#print axioms WCT.Strong.slow
#print axioms WCT.Strong.bending
