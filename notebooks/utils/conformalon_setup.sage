## Define spacetime
print("1) Setting up sapcetime")
M = Manifold(4, 'M', latex_name = r'\mathcal{M}', structure = 'Lorentzian')         

# spherical coordiantes
sph.<t,r,th,ph> = M.chart(r"t:(-oo,+oo):t r:(0,+oo):r th:(0,pi):\theta ph:(0,2*pi):\phi")
f_fun = function("f")
h_fun = function("h")
g = M.metric(name = "g", latex_name = "g")
g[0,0] = -f_fun(r)
g[1,1] = 1/h_fun(r)
g[2,2] = r^2
g[3,3] = r^2*(sin(th))^2

print("defined manifold M and metric g")

print("2) Calculate geometry")
geom = calculateGeometricStruct(g, True)

geom["Riem"] = g.riemann().up(g)
geom["Riem"].set_name(latex_name = r"\mathrm{Riem}["+g._latex_name+r"]^4_0")

geom["K"] = geom["Riem"]["^ijkl"]*geom["Riem"].down(g)["_ijkl"]
geom["K"].set_name(latex_name = r"\mathcal{K}["+g._latex_name+r"]")

print("\ngeometry stored in: geom")

print("3) Calculate conformal invariants")
cinva = calculateInvariants(geom)
cinva["CC"].set_name(latex_name = r"F["+g._latex_name+r"]")

print("\nconformal invariants stored in: cinva")

## Scalar fields

print("5) Define scalar field: phi")
phi_fun = function("phi_fun", latex_name=r"\varphi")
phi = M.scalar_field(name = r"\varphi")
phi.add_expr(phi_fun(r), sph)
mv_phi = calculateMVstruct(geom, phi)

mv_phi["pan4_phi"] = paneitz4(geom, mv_phi)

print("\nrelevant info about phi stored in: mv_phi")

print("6) Define scalar field: psi")
psi_fun = function("psi_fun", latex_name=r"\psi")
psi = M.scalar_field(name = r"\psi")
psi.add_expr(psi_fun(r), sph)
psi.display()

mv_psi = calculateMVstruct(geom, psi)
mv_psi["pan4_psi"] = paneitz4(geom, mv_psi)

print("\nrelevant info about psi stored in: mv_psi")

print("7) Define utility functions and classes")

f_vec = [var("f_vec_%s"%(i), latex_name = (r"f^{"+r"\prime"*i+r"}")) for i in range(0, 4 + 1)]
h_vec = [var("h_vec_%s"%(i), latex_name = (r"h^{"+r"\prime"*i+r"}")) for i in range(0, 4 + 1)]
phi_vec = [var("phi_vec_%s"%(i), latex_name = (r"\varphi^{"+r"\prime"*i+r"}")) for i in range(0, 4 + 1)]
psi_vec = [var("psi_vec_%s"%(i), latex_name = (r"\psi^{"+r"\prime"*i+r"}")) for i in range(0, 4 + 1)]
