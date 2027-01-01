(* Identities in paired.stan, .observations() and rho2logsdr. *)
$HistoryLength = 0;
same[x_, y_, assumptions_:True] := TrueQ[FullSimplify[x == y, assumptions]];

(* Compute the variance from the density for any excess df h > 0. *)
nu = 2 + h;
student = Gamma[(nu + 1)/2] (1 + t^2/nu)^(-(nu + 1)/2)/(Sqrt[nu Pi] Gamma[nu/2]);
moment = Integrate[t^2 student, {t, -Infinity, Infinity}, Assumptions -> h > 0];
scale = sd Sqrt[h/nu];

(* Recover the defining precision fraction, midpoint and effect. *)
var1 = v/(2 rho);
var2 = v/(2 (1 - rho));
pooled = Sqrt[(n1 var1 + n2 var2)/(n1 + n2)];
mu1 = mu - delta pooled/2;
mu2 = mu + delta pooled/2;
domain = v > 0 && 0 < rho < 1 && n1 > 0 && n2 > 0;
ratio = Log[Sqrt[var2/var1]];

(* Support changes of variable in the joint density. *)
q[x_] := 1/(1 + Exp[-x]);
bounded = a + (b - a) q[z];
chart = (b - a) q[z] q[-z];
realLine = Element[z, Reals];

(* Maximal retained sum of squares. k points at one, one at r,
   the rest at zero, on the unit interval. *)
p = (k + r)/n;
ss = k (1 - p)^2 + (r - p)^2 + (n - k - 1) p^2;
bound = (k (n (1 - 2 p) + k) + (n - 1) r^2)/n;

checks = {
  "Student variance" -> same[scale^2 moment, sd^2, h > 0],
  "reference variance" -> same[2/(1/var1 + 1/var2), v, domain],
  "precision share" -> same[(1/var1)/(1/var1 + 1/var2), rho, domain],
  "midpoint" -> same[(mu1 + mu2)/2, mu],
  "standardized difference" -> same[(mu2 - mu1)/Sqrt[(n1 var1 + n2 var2)/(n1 + n2)], delta, domain],
  "inverse ratio" -> same[q[2 ratio], rho, domain],
  "ratio derivative" -> same[D[ratio, rho], 1/(2 rho (1 - rho)), domain],
  "bounded Jacobian" -> same[Abs[D[bounded, z]], chart, a < b && realLine],
  "lower Jacobian" -> same[Abs[D[a + Exp[z], z]], Exp[z], realLine],
  "upper Jacobian" -> same[Abs[D[b - Exp[z], z]], Exp[z], realLine],
  "precision complement" -> same[1 - bounded, 1 - b + (b - a) q[-z], realLine],
  "window bound" -> same[ss, bound, n > 0]
};
Print[Column[checks]];
Exit[If[AllTrue[Values[checks], TrueQ], 0, 1]]
