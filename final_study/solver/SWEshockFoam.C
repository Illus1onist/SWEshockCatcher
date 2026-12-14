/*---------------------------------------------------------------------------*\
    SWEshockFoam (limiter comparison): 2D shallow-water solver on an OpenFOAM mesh.

    Equations (flat bed, Cartesian):
        d_t h     + div(h U)               = 0
        d_t (h U) + div(h U U + g h^2/2 I) = 0

    Axisymmetric 1D option (`radial true` in controlDict), r-weighted:
        d_t (r h)   + d_r (r h u)                 = 0
        d_t (r h u) + d_r (r h u^2 + g/2 r h^2)   = g/2 h^2

    Numerics:
      * HLL (1D) / HLLC (2D) Riemann flux; the tangential velocity is
        carried through the HLLC contact;
      * MUSCL reconstruction with a selectable slope limiter: the original
        Bath-Jespersen limiter (`limiterType bj`, the validated default) or a
        one-sided-slope minmod limiter (`limiterType minmod`).  `muscl false`
        is identical to `limiterType first`;
      * selectable time integrator: forward Euler (`timeIntegrator euler`,
        the validated default) or the two-stage SSP Runge-Kutta SSPRK2
        (`timeIntegrator ssprk2`), applied conservatively to the conserved
        variables h and hU;
      * CFL time step, dry floor and dry tolerance;
      * solid walls / symmetry use F = (0, p_wall n) directly (mirroring
        the state in a Riemann solver adds spurious momentum);
      * radial mode weights the face fluxes by r_f and adds the geometric
        source g/2 h^2.

    Mesh scope of `limiterType minmod`: the one-sided slopes are taken from
    the nearest cellCells neighbours in the (two or three) separated
    coordinate directions, i.e. the limiter is only meaningful on face-
    aligned, essentially orthogonal Cartesian blockMesh meshes.  It is NOT
    a general unstructured/polyhedral limiter and no TVD claim is made for
    the system or for 2D.  The Barth-Jespersen path is unchanged and remains
    the mesh-independent choice.

    The face loop works on an arbitrary mesh; the 1D cases are strips with
    two empty directions, the 2D cases have one empty direction.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

// Barth-Jespersen limiter: scale the reconstructed face value so that it
// does not leave the cell-neighbour range.
static Foam::scalar limiter
(
    const Foam::scalar q, const Foam::scalar qMin,
    const Foam::scalar qMax, const Foam::scalar qFace
)
{
    if (qFace > q)
    {
        return Foam::min(1.0, (qMax - q)/Foam::max(qFace - q, SMALL));
    }
    if (qFace < q)
    {
        return Foam::min(1.0, (qMin - q)/Foam::min(qFace - q, -SMALL));
    }
    return 1.0;
}

// minmod of two arguments: 0 when they disagree in sign.
static Foam::scalar minmod2(const Foam::scalar a, const Foam::scalar b)
{
    if (a*b <= 0)
    {
        return 0.0;
    }
    return (a > 0 ? Foam::min(a, b) : Foam::max(a, b));
}

// Scalar minmod/generalized-minmod/van-Leer limited cell gradient: for each separated coordinate
// direction take the one-sided slopes from the nearest cellCells neighbour
// on the -axis (backward) and on the +axis (forward) side and limit them.
// Missing neighbour on a side (boundary / empty patch) -> slope 0 there.
// Aligned orthogonal Cartesian meshes only.
static Foam::vector minmodGrad
(
    const Foam::label celli,
    const Foam::scalar q,
    const Foam::scalarField& qf,
    const Foam::vectorField& C,
    const Foam::labelListList& cellCells,
    const Foam::vector& meshD,
    const Foam::word& limiterType,
    const Foam::scalar theta
)
{
    Foam::vector gLim = Foam::vector::zero;
    for (Foam::direction k = 0; k < 3; ++k)
    {
        if (meshD[k] < 0) continue;
        Foam::scalar back = 0, forw = 0;
        Foam::scalar distBack = GREAT, distForw = GREAT;
        forAll(cellCells[celli], j)
        {
            const Foam::label m = cellCells[celli][j];
            const Foam::vector dm = C[m] - C[celli];
            const Foam::scalar dx = dm[k];
            if (Foam::mag(dx) < SMALL) continue;
            Foam::vector transverse = dm;
            transverse[k] = 0;
            if (Foam::mag(transverse) > 1e-8*Foam::mag(dx)) continue;
            const Foam::scalar slope = (qf[m] - q)/dx;
            if (dx > 0 && dx < distForw)
            {
                distForw = dx; forw = slope;
            }
            if (dx < 0 && -dx < distBack)
            {
                distBack = -dx; back = slope;
            }
        }
        if (limiterType == "gminmod")
        {
            gLim[k] = minmod2(minmod2(theta*back, 0.5*(back + forw)), theta*forw);
        }
        else if (limiterType == "vanleer")
        {
            // Harmonic mean; evaluate with a bounded ratio to avoid
            // overflow/underflow in the product of two slopes.
            if ((back > 0 && forw > 0) || (back < 0 && forw < 0))
            {
                const Foam::scalar small = Foam::min(Foam::mag(back), Foam::mag(forw));
                const Foam::scalar large = Foam::max(Foam::mag(back), Foam::mag(forw));
                gLim[k] = (back > 0 ? 1.0 : -1.0)*small*(2.0/(1.0 + small/large));
            }
        }
        else
        {
            gLim[k] = minmod2(back, forw);
        }
    }
    return gLim;
}

// Two-wave HLL flux.  Fd is the mass flux and Ff the momentum flux in the
// +nf direction (owner -> neighbour).
static void hll
(
    const Foam::scalar dL, const Foam::vector& UL,
    const Foam::scalar dR, const Foam::vector& UR,
    const Foam::vector& nf, const Foam::scalar g,
    Foam::scalar& Fd, Foam::vector& Ff
)
{
    const Foam::scalar unL = UL & nf;
    const Foam::scalar unR = UR & nf;
    const Foam::scalar cL = Foam::sqrt(g*dL);
    const Foam::scalar cR = Foam::sqrt(g*dR);
    const Foam::scalar SL = Foam::min(unL - cL, unR - cR);
    const Foam::scalar SR = Foam::max(unL + cL, unR + cR);
    const Foam::scalar FLd = dL*unL;
    const Foam::vector FLf = dL*unL*UL + 0.5*g*dL*dL*nf;
    const Foam::scalar FRd = dR*unR;
    const Foam::vector FRf = dR*unR*UR + 0.5*g*dR*dR*nf;

    if (SL >= 0)
    {
        Fd = FLd; Ff = FLf;
    }
    else if (SR <= 0)
    {
        Fd = FRd; Ff = FRf;
    }
    else
    {
        const Foam::scalar den = SR - SL;
        Fd = (SR*FLd - SL*FRd + SL*SR*(dR - dL))/den;
        Ff = (SR*FLf - SL*FRf + SL*SR*(dR*UR - dL*UL))/den;
    }
}

// Three-wave HLLC flux.  The contact/shear wave is needed in 2D; for the
// 1D SWE the two-wave HLL flux is kept (the project's validated choice).
static void hllc
(
    const Foam::scalar dL, const Foam::vector& UL,
    const Foam::scalar dR, const Foam::vector& UR,
    const Foam::vector& nf, const Foam::scalar g,
    const Foam::scalar dMin,
    Foam::scalar& Fd, Foam::vector& Ff
)
{
    const Foam::scalar unL = UL & nf;
    const Foam::scalar unR = UR & nf;
    const Foam::vector utL = UL - unL*nf;
    const Foam::vector utR = UR - unR*nf;
    const Foam::scalar cL = Foam::sqrt(g*dL);
    const Foam::scalar cR = Foam::sqrt(g*dR);
    const Foam::scalar SL = Foam::min(unL - cL, unR - cR);
    const Foam::scalar SR = Foam::max(unL + cL, unR + cR);
    const Foam::scalar pL = 0.5*g*dL*dL;
    const Foam::scalar pR = 0.5*g*dR*dR;

    const Foam::scalar den = dL*(SL - unL) - dR*(SR - unR);
    const Foam::scalar SM = (Foam::mag(den) > SMALL)
        ? (pR - pL + dL*unL*(SL - unL) - dR*unR*(SR - unR))/den
        : 0.5*(unL + unR);

    const Foam::scalar dLs =
        Foam::max(dL*(SL - unL)/Foam::min(SL - SM, -SMALL), dMin);
    const Foam::scalar dRs =
        Foam::max(dR*(SR - unR)/Foam::max(SR - SM, SMALL), dMin);
    const Foam::vector huLs = dLs*(SM*nf + utL);
    const Foam::vector huRs = dRs*(SM*nf + utR);

    const Foam::scalar FLd = dL*unL;
    const Foam::vector FLf = dL*unL*UL + pL*nf;
    const Foam::scalar FRd = dR*unR;
    const Foam::vector FRf = dR*unR*UR + pR*nf;

    if (SL >= 0)
    {
        Fd = FLd; Ff = FLf;
    }
    else if (SM >= 0)
    {
        Fd = FLd + SL*(dLs - dL);
        Ff = FLf + SL*(huLs - dL*UL);
    }
    else if (SR > 0)
    {
        Fd = FRd + SR*(dRs - dR);
        Ff = FRf + SR*(huRs - dR*UR);
    }
    else
    {
        Fd = FRd; Ff = FRf;
    }
}

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar g = 9.81;
    const scalar dMin = 1e-10;
    const scalar dryTol =
        runTime.controlDict().lookupOrDefault<scalar>("dryTol", 1e-8);
    const scalar cfl =
        runTime.controlDict().lookupOrDefault<scalar>("cfl", 0.1);

    // Below this depth a face falls back to first order: reconstructing
    // h and u separately at a drying front creates spurious velocities.
    const scalar dryRecon =
        runTime.controlDict().lookupOrDefault<scalar>("dryRecon", 1e-4);

    // `radial true` selects the 1D r-weighted axisymmetric form.
    const bool radial =
        runTime.controlDict().lookupOrDefault<bool>("radial", false);
    const scalar maxDeltaT =
        runTime.controlDict().lookupOrDefault<scalar>("maxDeltaT", 0.01);

    // MUSCL on/off; the first-order fallback is useful for diagnosing
    // boundary and limiter behaviour.
    const bool muscl =
        runTime.controlDict().lookupOrDefault<bool>("muscl", true);

    // Slope limiter: "bj" (Barth-Jespersen, validated default),
    // "minmod" (one-sided cellwise minmod, aligned orthogonal meshes only)
    // or "first" (no reconstruction).  muscl false overrides to "first".
    word limiterType =
        runTime.controlDict().lookupOrDefault<word>("limiterType", "bj");
    if (!muscl)
    {
        limiterType = "first";
    }

    const bool useBJ = (limiterType == "bj");
    const bool useMinmod = (limiterType == "minmod" || limiterType == "gminmod" || limiterType == "vanleer");
    const scalar limiterTheta = runTime.controlDict().lookupOrDefault<scalar>("limiterTheta", 1.5);
    if (limiterType == "gminmod" && !(limiterTheta >= 1.0 && limiterTheta <= 2.0))
    {
        FatalErrorInFunction << "limiterTheta must be in [1,2]" << exit(FatalError);
    }
    const bool useRecon = useBJ || useMinmod;

    // Time integrator: "euler" (default, validated) or "ssprk2".
    const word timeIntegrator =
        runTime.controlDict().lookupOrDefault<word>("timeIntegrator", "euler");

    // More than one geometric dimension -> HLLC; a 1D strip -> HLL.
    const bool multiD = (mesh.nGeometricD() > 1);

    // Optional override: "hll", "hllc" or "auto" (HLL in 1D, HLLC in 2D).
    const word riemann =
        runTime.controlDict().lookupOrDefault<word>("riemann", "auto");
    const bool useHLLC = (riemann == "hllc") || (riemann == "auto" && multiD);

    if (radial && mesh.nGeometricD() != 1)
    {
        FatalErrorInFunction
            << "The radial switch is implemented for the 1D axisymmetric "
            << "strip only (one geometric dimension)." << exit(FatalError);
    }

    if (limiterType != "bj" && limiterType != "minmod" && limiterType != "gminmod" && limiterType != "vanleer" && limiterType != "first")
    {
        FatalErrorInFunction
            << "Unknown limiterType '" << limiterType << "'.  "
            << "Valid values: bj, minmod, gminmod, vanleer, first." << exit(FatalError);
    }

    if (timeIntegrator != "euler" && timeIntegrator != "ssprk2")
    {
        FatalErrorInFunction
            << "Unknown timeIntegrator '" << timeIntegrator << "'.  "
            << "Valid values: euler, ssprk2." << exit(FatalError);
    }

    volScalarField depth
    (
        IOobject("h", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );
    volVectorField flux
    (
        IOobject("hU", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
        mesh
    );

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const vectorField& Sf = mesh.Sf();
    const scalarField& magSfInternal = mesh.magSf();
    const vectorField& C = mesh.C();
    const vectorField& Cf = mesh.faceCentres();
    const scalarField& V = mesh.V();
    const cellList& cells = mesh.cells();
    const labelListList& cellCells = mesh.cellCells();

    // `mesh.magSf()` is a surfaceScalarField: converting it to a plain
    // scalarField gives only the internal faces.  The cell update and the
    // CFL loop need the areas of *all* faces, boundary faces included.
    scalarField magSf(mesh.nFaces(), 0.0);
    for (label fi = 0; fi < mesh.nInternalFaces(); ++fi)
    {
        magSf[fi] = magSfInternal[fi];
    }
    forAll(mesh.boundary(), pi)
    {
        const fvPatch& p = mesh.boundary()[pi];
        const scalarField& pmag = p.magSf();
        forAll(p, fi)
        {
            magSf[p.start() + fi] = pmag[fi];
        }
    }

    // Radial weighting: r at cell and face centres (axis at x = 0).
    scalarField rCell(mesh.nCells(), 1.0);
    scalarField rFace(mesh.nFaces(), 1.0);
    if (radial)
    {
        forAll(C, i)
        {
            rCell[i] = max(C[i].x(), SMALL);
        }
        forAll(Cf, fi)
        {
            rFace[fi] = max(Cf[fi].x(), 0.0);
        }
    }

    // Unit separated directions of the mesh; the minmod limiter works along
    // these axes only (aligned orthogonal meshes).
    const Vector<label> meshDirections = mesh.geometricD();
    const vector meshD(meshDirections.x(), meshDirections.y(), meshDirections.z());

    const dimensionedScalar hFloor("hFloor", depth.dimensions(), dMin);

    Info<< "SWEshockFoam (limiter comparison): "
        << (radial ? "radial (r-weighted)" : "Cartesian")
        << ", " << (useHLLC ? "HLLC" : "HLL") << " flux"
        << ", limiterType=" << limiterType << ", limiterTheta=" << limiterTheta
        << ", timeIntegrator=" << timeIntegrator << endl;

    if (useMinmod)
    {
        Info<< "    Coordinate slope limiter: limited one-sided slopes along "
            << "the aligned mesh directions only; intended for orthogonal "
            << "Cartesian blockMesh cases." << endl;
    }

    while (runTime.loop())
    {
        // The full step is handled here: for SSPRK2 the flux/update block is
        // executed twice with the same dt, after which h and hU are combined
        // conservatively.  runTime.loop()/write()/CFL run once per step.
        const label nStages = (timeIntegrator == "ssprk2") ? 2 : 1;

        scalarField d0 = depth.internalField();
        vectorField hu0 = flux.internalField();

        for (label stage = 0; stage < nStages; ++stage)
        {
            scalarField d = depth.internalField();
            vectorField hu = flux.internalField();

            vectorField U = hu/max(d, dMin);
            forAll(d, i)
            {
                d[i] = max(d[i], dMin);
                if (d[i] < dryTol) U[i] = vector::zero;
            }

            // Make the boundary values consistent with the current state
            // before the gradients are evaluated.  `hSafe` avoids 0/0 in
            // hU/h at dry boundaries.
            depth.primitiveFieldRef() = d;
            flux.primitiveFieldRef() = hu;
            depth.correctBoundaryConditions();
            flux.correctBoundaryConditions();

            const volVectorField gradD = fvc::grad(depth);
            const volScalarField hSafe = max(depth, hFloor);
            const volTensorField gradU = fvc::grad(flux/hSafe);

            // Cell min/max for the Barth-Jespersen limiter.
            scalarField dMax = d, dMinC = d;
            vectorField UMax = U, UMin = U;
            if (useBJ)
            {
                forAll(d, i)
                {
                    forAll(cellCells[i], j)
                    {
                        const label m = cellCells[i][j];
                        dMax[i] = max(dMax[i], d[m]);
                        dMinC[i] = min(dMinC[i], d[m]);
                        for (direction k = 0; k < 3; ++k)
                        {
                            UMax[i][k] = max(UMax[i][k], U[m][k]);
                            UMin[i][k] = min(UMin[i][k], U[m][k]);
                        }
                    }
                }
            }

            // Cellwise minmod gradients of h and of each U component
            // (aligned orthogonal meshes only).
            scalarField dLin(d.size(), 0.0);
            vectorField ULin(d.size(), vector::zero);
            vectorField gDLin(d.size(), vector::zero);
            vectorField gUxLin(d.size(), vector::zero);
            vectorField gUyLin(d.size(), vector::zero);
            vectorField gUzLin(d.size(), vector::zero);
            if (useMinmod)
            {
                scalarField Ux(d.size(), 0.0), Uy(d.size(), 0.0), Uz(d.size(), 0.0);
                forAll(d, i)
                {
                    Ux[i] = U[i].x();
                    Uy[i] = U[i].y();
                    Uz[i] = U[i].z();
                }
                forAll(d, i)
                {
                    gDLin[i] = minmodGrad(i, d[i], d, C, cellCells, meshD, limiterType, limiterTheta);
                    gUxLin[i] = minmodGrad(i, Ux[i], Ux, C, cellCells, meshD, limiterType, limiterTheta);
                    gUyLin[i] = minmodGrad(i, Uy[i], Uy, C, cellCells, meshD, limiterType, limiterTheta);
                    gUzLin[i] = minmodGrad(i, Uz[i], Uz, C, cellCells, meshD, limiterType, limiterTheta);
                }
            }

            scalarField Fd(mesh.nFaces(), 0.0);
            vectorField Ff(mesh.nFaces(), vector::zero);

            // ---------- internal faces ----------
            forAll(own, fi)
            {
                const label o = own[fi];
                const label n = nei[fi];
                const vector nf = Sf[fi]/magSf[fi];
                const vector df = 0.5*(C[o] + C[n]) - C[o];
                const vector dn = 0.5*(C[o] + C[n]) - C[n];

                // Unlimited face values.
                scalar dLo, dRo;
                vector ULo, URo;

                if (useRecon && d[o] >= dryRecon && d[n] >= dryRecon)
                {
                    if (useBJ)
                    {
                        dLo = d[o] + (gradD[o] & df);
                        dRo = d[n] + (gradD[n] & dn);
                        ULo = U[o] + (gradU[o] & df);
                        URo = U[n] + (gradU[n] & dn);

                        // Barth-Jespersen limiter (component-wise for U).
                        const scalar phL = limiter(d[o], dMinC[o], dMax[o], dLo);
                        const scalar phR = limiter(d[n], dMinC[n], dMax[n], dRo);
                        dLo = d[o] + phL*(dLo - d[o]);
                        dRo = d[n] + phR*(dRo - d[n]);

                        for (direction k = 0; k < 3; ++k)
                        {
                            const scalar pl = limiter(U[o][k], UMin[o][k], UMax[o][k], ULo[k]);
                            const scalar pr = limiter(U[n][k], UMin[n][k], UMax[n][k], URo[k]);
                            ULo[k] = U[o][k] + pl*(ULo[k] - U[o][k]);
                            URo[k] = U[n][k] + pr*(URo[k] - U[n][k]);
                        }
                    }
                    else
                    {
                        // minmod: the cellwise limited gradients already carry
                        // the limiter, no extra per-face scaling.
                        dLo = d[o] + (gDLin[o] & df);
                        dRo = d[n] + (gDLin[n] & dn);
                        ULo = U[o]
                            + vector
                              (
                                  gUxLin[o] & df,
                                  gUyLin[o] & df,
                                  gUzLin[o] & df
                              );
                        URo = U[n]
                            + vector
                              (
                                  gUxLin[n] & dn,
                                  gUyLin[n] & dn,
                                  gUzLin[n] & dn
                              );
                    }
                }
                else
                {
                    dLo = d[o];
                    dRo = d[n];
                    ULo = U[o];
                    URo = U[n];
                }

                const scalar dL = max(dLo, dMin);
                const scalar dR = max(dRo, dMin);

                // Use HLLC only for genuinely wet 2D faces; HLL is more robust
                // at a wet/dry interface.
                if (useHLLC && dL > 10.0*dryTol && dR > 10.0*dryTol)
                {
                    hllc(dL, ULo, dR, URo, nf, g, dMin, Fd[fi], Ff[fi]);
                }
                else
                {
                    hll(dL, ULo, dR, URo, nf, g, Fd[fi], Ff[fi]);
                }
            }

            // ---------- boundary faces ----------
            forAll(mesh.boundary(), pi)
            {
                const fvPatch& p = mesh.boundary()[pi];
                if (p.type() == "empty") continue;

                const scalarField pd = depth.boundaryField()[pi].patchInternalField();
                const vectorField pu = flux.boundaryField()[pi].patchInternalField();
                const vectorField pSf = p.Sf();
                const scalarField pmag = p.magSf();
                const word& patchType = p.type();
                const word& fieldType = flux.boundaryField()[pi].type();

                const bool wallLike =
                    patchType == "wall"
                 || patchType == "symmetry"
                 || fieldType == "slip"
                 || fieldType == "symmetry"
                 || fieldType == "wall";

                forAll(p, fi)
                {
                    const label facei = p.start() + fi;
                    const vector nf = pSf[fi]/max(pmag[fi], SMALL);

                    const scalar dL = max(pd[fi], dMin);
                    const vector UL = pu[fi]/max(pd[fi], dMin);

                    if (wallLike)
                    {
                        // Solid wall / symmetry: no mass flux, hydrostatic
                        // pressure only.  This is the exact wall flux; the
                        // mirror-state Riemann trick would add 2h u^2 + h u c.
                        Fd[facei] = 0.0;
                        Ff[facei] = 0.5*g*dL*dL*nf;
                    }
                    else
                    {
                        // zeroGradient / transmissive: ghost state = interior.
                        hll(dL, UL, dL, UL, nf, g, Fd[facei], Ff[facei]);
                    }
                }
            }

            // ---------- update ----------
            // The same dt is used by both SSPRK2 stages.
            const scalar dt = runTime.deltaTValue();

            forAll(d, i)
            {
                scalar sumD = 0.0;
                vector sumF = vector::zero;

                // The face flux is stored in the owner -> neighbour direction.
                // For a neighbour cell the outward normal is -nf, hence the
                // sign.  (Adding both faces with + was the instability that
                // blew up the wet pipe run.)
                forAll(cells[i], j)
                {
                    const label facei = cells[i][j];
                    const scalar sgn = (own[facei] == i) ? 1.0 : -1.0;
                    const scalar w = magSf[facei]*rFace[facei];
                    sumD += sgn*Fd[facei]*w;
                    sumF += sgn*Ff[facei]*w;
                }

                const scalar r = rCell[i];
                scalar q0 = r*d[i] - dt/V[i]*sumD;
                vector q1 = r*hu[i] - dt/V[i]*sumF;

                if (radial)
                {
                    // Geometric source of the r-weighted momentum equation.
                    q1.x() += dt*0.5*g*d[i]*d[i];
                }

                q0 = max(q0, dMin*r);
                const scalar dn = max(q0/r, dMin);
                vector un = q1/q0;
                if (dn < dryTol) un = vector::zero;

                d[i] = dn;
                U[i] = un;
            }

            forAll(d, i)
            {
                depth[i] = d[i];
                flux[i] = d[i]*U[i];
            }

            if (stage == nStages - 1 && timeIntegrator == "ssprk2")
            {
                // Conservative combination of the initial state and the
                // second FE stage result: mean of h and hU (never of U).
                scalarField dC = depth.internalField();
                vectorField huC = flux.internalField();
                forAll(dC, i)
                {
                    dC[i] = 0.5*d0[i] + 0.5*dC[i];
                    huC[i] = 0.5*hu0[i] + 0.5*huC[i];

                    // Floor and dry-tolerance zeroing after the combination.
                    if (dC[i] < dMin) dC[i] = dMin;
                    if (dC[i] < dryTol) huC[i] = vector::zero;
                }
                depth.primitiveFieldRef() = dC;
                flux.primitiveFieldRef() = huC;
            }

            depth.correctBoundaryConditions();
            flux.correctBoundaryConditions();
        }

        // CFL: the smallest cell length V/max(A_face), as in OpenFOAM.
        // Evaluated once per full step from the final state.
        {
            const scalarField& dF = depth.internalField();
            const vectorField& huF = flux.internalField();
            const vectorField UF = huF/max(dF, dMin);

            scalar dtNew = GREAT;
            forAll(dF, i)
            {
                scalar maxA = 0.0;
                forAll(cells[i], j)
                {
                    maxA = max(maxA, magSf[cells[i][j]]);
                }
                const scalar len = V[i]/max(maxA, SMALL);
                const scalar sp = mag(UF[i]) + Foam::sqrt(g*dF[i]);
                dtNew = min(dtNew, len/max(sp, SMALL));
            }
            runTime.setDeltaT(min(cfl*dtNew, maxDeltaT));
        }

        Info<< "t=" << runTime.timeName()
            << " dt=" << runTime.deltaTValue()
            << " dmin=" << gMin(depth.internalField())
            << " dmax=" << gMax(depth.internalField()) << endl;

        runTime.write();
    }

    Info<< "End" << endl;
    return 0;
}
