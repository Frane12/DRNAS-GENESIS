"""Research diagnostics for one unforced periodic Fourier-Galerkin velocity."""
SCHEMA = "DRNAS_FLUID3D_1"
RADIUS = 1.0471975511965976  # pi/3, fixed across resolutions, [0,2pi]^3
SOURCES = ("trace", "near_quadrupole", "mixed_viscosity", "far")
POLICY = dict(schema=SCHEMA, domain="periodic [0,2pi]^3, volume means",
              samples="all RK4 output nodes", radius=RADIUS, sources=list(SOURCES),
              spectrum="ascending, pooled ties", scope="RESEARCH_ONLY", proof=False,
              R3="UNKNOWN", verified_claims=[])
