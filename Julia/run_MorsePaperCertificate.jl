# ==========================================================================
# COMPUTER-ASSISTED PROOF: ARNOLD'S MORSE ENUMERATION ASYMPTOTICS
#
# Original MATLAB proof by Bishal Dhakal, Michael Epstein, Erik Lundberg,
# and J.D. Mireles-James. See LICENSE and the Julia README.
#
# QuadGK supplies the PRELIMINARY, NONRIGOROUS Newton approximation.
# All claims are independently validated by the selected interval backend.
#
# Q(x,z) = 1+(2*x-x^2)*z+x^4*z^2/4
# G(z)   = integral_0^1 Q(x,z)^(-1/2) dx
# K(z)   = G(z)+2*z*G'(z)
# F(z)   = 1/(z*G(z)^2)
# ==========================================================================

backend = :both               # :IntervalArithmetic, :Arb, or :both
interval_precision = 53       # 53 = binary64; 64 or more = BigFloat
arb_precision = 64            # Arb/Acb working precision, in bits

using Dates
using Printf
import QuadGK
using QuadGK: quadgk

include("interval_backend.jl")
include("defineFunctions_ArnoldProblem_vectorized_intval.jl")
include("compute_Kz_intval.jl")

function run_MorsePaperCertificate(R, backend, bits; progress=stdout)
    println("Running the Morse paper certificate driver.")
    println("Julia $VERSION, $(Sys.MACHINE), $(Sys.KERNEL); Julia threads = $(Threads.nthreads())")
    println("IntervalArithmetic.jl $(Base.pkgversion(IA)); Arblib.jl $(Base.pkgversion(Arblib))")
    println("QuadGK $(Base.pkgversion(QuadGK)), preliminary Newton only")
    println("FLINT_jll $(Base.pkgversion(Arblib.FLINT_jll)); MPFR $(Base.MPFR.version())")
    println("Backend = $backend; precision = $bits bits; real interval type = $R")
    if backend == :IntervalArithmetic
        println("IA rounding mode = $(IA.configuration_options.rounding)")
        println("IA transcendental rounding uses MPFR.")
        get_zero_subnormals() && error("Flush-to-zero is incompatible with this proof.")
    end

    int(x) = point(R,x)
    zeroI, oneI, two, four = int(0), int(1), int(2), int(4)
    B = unit_disk_rectangle(R)
    effective = precision(lower((oneI+two)/two))
    effective == bits || error("Incorrect endpoint precision: $effective bits.")
    if R === Arb
        precision(exp(rectangle(zeroI,oneI))) == bits ||
            error("Incorrect working precision of the Acb exponential.")
    else
        precision(lower(real(exp(rectangle(zeroI,oneI))))) == bits ||
            error("Incorrect precision of the complex exponential.")
    end
    println("Checked effective real endpoint and complex exponential precision: $effective bits.")

    (Integrand_G, IntegrandPrime_G, IntegrandPrimePrime_G,
     D6_Integrand_G, D6_IntegrandPrime_G, D6_IntegrandPrimePrime_G,
     Integrand_K, Integrand_DK, Integrand_DDK,
     D6_Integrand_K, D6_Integrand_DK, D6_Integrand_DDK) =
        defineFunctions_ArnoldProblem_vectorized_intval(1)

    # Check that Q avoids the principal square-root branch cut throughout
    # each integration neighborhood.
    Qfun(x,z) = oneI .+ (two .* x .- x .^ 2) .* z .+ (x .^ 4 .* z .^ 2) ./ four

    proofClock = time_ns()
    stageClock = proofClock
    function milestone(label)
        now = time_ns()
        @printf("[PASS] %s | stage %.3f s | cumulative %.3f s\n", label, (now-stageClock)/1e9, (now-proofClock)/1e9)
        flush(stdout)
        if progress !== stdout
            @printf(progress,"[PASS] %s | %s | stage %.3f s | cumulative %.3f s\n", backend,label,(now-stageClock)/1e9,(now-proofClock)/1e9)
            flush(progress)
        end
        stageClock = now
    end
    stats = (calls=Ref(0),accepted=Ref(0),bisected=Ref(0),
             branch_failures=Ref(0),batches=Ref(0),refinement_failures=Ref(0))
    tolK = int("1e-16")
    tolDK = int("1e-6")
    tolDDK = int("1e-7")
    tolConstants = int("1e-15")
    tolLocal = int("1e-6")  # Author-approved change from 1e-5.

    # ======================================================================
    # PART 1: PRELIMINARY FLOATING-POINT NEWTON ITERATION (NOT A PROOF)
    # ======================================================================

    quadAbsTol = 1e-14
    quadRelTol = 5e-14
    maxNewton = 10
    Kfloat(zz) = first(quadgk(x -> Integrand_K(x,zz),0.0,1.0;
                            atol=quadAbsTol,rtol=quadRelTol))
    DKfloat(zz) = first(quadgk(x -> Integrand_DK(x,zz),0.0,1.0;
                             atol=quadAbsTol,rtol=quadRelTol))

    z = 16.0
    for j in 1:maxNewton
        kval = Kfloat(z)
        dkval = DKfloat(z)
        isfinite(kval) && isfinite(dkval) && dkval != 0 ||
            error("Preliminary floating-point Newton evaluation failed.")
        znew = z - kval/dkval
        isfinite(znew) && znew > 0 ||
            error("Preliminary Newton iteration left the positive real axis.")
        @printf("Floating Newton %2d: z = %.17g, |K| = %.3e\n",j,znew,abs(kval))
        if abs(znew-z) <= 1e-14*max(1,abs(znew))
            z = znew
            break
        end
        z = znew
    end

    floatResidual = Kfloat(z)
    println("\n===== Preliminary approximation (NONRIGOROUS) =====")
    @printf("z                    = %.17g\n",z)
    @printf("K(z), floating point = %.17e\n",floatResidual)
    isfinite(floatResidual) && abs(floatResidual) <= 1e-11 ||
        error("Preliminary Newton solve is insufficiently accurate.")

    milestone("Preliminary Newton approximation (NONRIGOROUS)")

    # The Float64 center is treated as an exact, representable input.
    @printf("Exact Newton center: binary64 hex %016x\n",reinterpret(UInt64,z))
    z_bar = int(z)
    lower(z_bar) == z == upper(z_bar) || error("The Newton center is not exact.")

    # ======================================================================
    # PART 2: RIGOROUS EVALUATION OF K, K', AND K''
    # ======================================================================

    println("\n===== Rigorous evaluation at the Newton center and disk =====")
    Kz_int = compute_Kz_intval(Integrand_K,D6_Integrand_K,Qfun,z_bar,tolK; stats)
    DKz_int = compute_Kz_intval(Integrand_DK,D6_Integrand_DK,Qfun,z_bar,tolDK; stats)
    modulus_lower(DKz_int) > 0 ||
        error("Could not exclude 0 from the enclosure of K'(z_bar).")

    # Exact inverse derivative a = 1/K'(z_bar), rigorously enclosed.
    a = checked(oneI / DKz_int)
    r_star = int("1e-4")
    D2Kz_int = compute_Kz_intval(Integrand_DDK,D6_Integrand_DDK,Qfun,
                                z_bar + r_star*B,tolDDK; stats)
    paper_interval("K(z_bar)",real(Kz_int))
    paper_interval("K'(z_bar)",real(DKz_int))
    paper_bound(R,"sup |K''| on the r_star disk",modulus_upper(D2Kz_int),1)

    milestone("Rigorous quadrature of K, K′ and K″")

    # ======================================================================
    # PART 3: NEWTON–KANTOROVICH VALIDATION
    # ======================================================================
    # Y >= |a*K(z_bar)|, Z >= |a|*sup_{z in B(z_bar,r_star)} |K''(z)|.
    # The endpoints used for Y and Z are exact representable upper bounds.

    Y = int(modulus_upper(a*Kz_int))
    Z = int(modulus_upper(a*D2Kz_int))
    Delta = oneI - four*Y*Z
    lower(Delta) > 0 && lower(Z) > 0 ||
        error("Newton–Kantorovich discriminant/positivity check failed.")

    sqrtDelta = checked(sqrt(Delta))
    # Stable smaller root, and the larger root limited by r_star.
    r1 = upper((two*Y)/(oneI+sqrtDelta))
    r_plus = (oneI+sqrtDelta)/(two*Z)
    r2 = min(lower(r_plus),lower(r_star))
    contractionBound = upper(Z*int(r2))
    r1 > 0 && r1 < r2 && contractionBound < 1 ||
        error("Could not certify existence and isolation of the saddle point.")

    # A separate strict radii-polynomial check at an interior radius.
    r_test = r1 + (r2-r1)/2
    r1 < r_test < r2 || error("The strict test radius is not interior.")
    p_test = Z*int(r_test)^2 - int(r_test) + Y
    upper(p_test) < 0 || error("Strict negativity of the radii polynomial not certified.")

    println("\n===== Newton–Kantorovich validation =====")
    paper_bound(R,"Y",upper(Y),1)
    paper_bound(R,"Z",upper(Z),1)
    paper_bound(R,"1 - 4*Y*Z",lower(Delta),-1)
    paper_bound(R,"Small root upper bound r1",r1,1)
    paper_bound(R,"Uniqueness radius r2",r2,-1)
    paper_bound(R,"Contraction bound",contractionBound,1)
    paper_bound(R,"p(r_test)",upper(p_test),1)
    manuscriptD = int("3.245e-12")
    manuscriptPD = Y + Z*manuscriptD^2 - manuscriptD
    paper_bound(R,"p(3.245e-12) (December manuscript comparison)",upper(manuscriptPD),1)
    paper_bound(R,"Z*r_star",upper(Z*r_star),1)
    println("SUCCESS: K has one zero in B(z_bar,r2), lying in B(z_bar,r1).")

    milestone("Lemma 2.1: existence and isolation of saddle zero")

    # Realness follows from uniqueness and conjugation. z_bar is thin,
    # so it coincides with the real midpoint used by the MATLAB driver.
    r0_ball = checked(z_bar + int(r1)*B)
    r0I = real(r0_ball)
    lower(r0I) > 0 || error("Saddle-point enclosure is not strictly positive.")

    DK_upperI = real(DKz_int) + int(r1)*checked(abs(D2Kz_int))
    upper(DK_upperI) < 0 || error("Could not validate K'(r0)<0 via the Newton disk.")
    println("\n===== Nondegeneracy validation =====")
    paper_bound(R,"K'(r0) (coarse)",upper(DK_upperI),1)

    milestone("Lemma 2.1: realness by symmetry and nondegeneracy check")

    # ======================================================================
    # PART 4: VALIDATED ASYMPTOTIC CONSTANTS
    # ======================================================================

    G0I = real(compute_Kz_intval(Integrand_G,D6_Integrand_G,Qfun,r0I,tolConstants; stats))
    Kprime0I = real(compute_Kz_intval(Integrand_DK,D6_Integrand_DK,Qfun,r0I,tolConstants; stats))
    lower(G0I) > 0 && upper(Kprime0I) < 0 ||
        error("Signs G(r0)>0 and K'(r0)<0 not both certified.")

    rhoI = checked(oneI / (r0I*G0I^2))
    omegaI = checked(-Kprime0I / (r0I*G0I))
    lower(omegaI) > 0 || error("The saddle point is not certified nondegenerate.")

    # Obtain pi as a validated interval.
    piI = checked(four*atan(oneI))
    CI = checked(oneI / sqrt(int(8)*piI*r0I*G0I*(-Kprime0I)))

    # Endpoint comparisons for Theorem 1.3 and Remark 2.
    prefactorI = checked(r0I*sqrt(rhoI))
    squarePrefactorI = r0I^2*rhoI
    lower(r0I) > 1 && upper(squarePrefactorI) < 225 && upper(int(100)*rhoI) < 77 ||
        error("The endpoint comparisons for the non-asymptotic bound failed.")

    println("\n===== Saddle and constants computed =====")
    paper_interval("r0",r0I)
    paper_interval("G(r0)",G0I)
    paper_interval("K'(r0)",Kprime0I)
    paper_interval("omega",omegaI)
    paper_interval("rho",rhoI)
    paper_interval("C",CI)
    paper_bound(R,"r0^2*rho (strictly below 225)",upper(squarePrefactorI),1)
    paper_bound(R,"100*rho (strictly below 77)",upper(int(100)*rhoI),1)

    milestone("Theorems 1.2–1.3: constants and endpoint comparisons")

    # ======================================================================
    # PART 5: STRICT LOCAL ANGULAR MONOTONICITY
    # ======================================================================
    # u_r(theta) = |G(r*exp(i*theta))|^2, u_r'(0) = 0 by real symmetry.

    alpha = int("0.2")
    Ntheta = 200  # Author-approved change from the original 100 panels.
    angularEdges = panel_edges(lower(zeroI),upper(alpha),Ntheta)
    minD2 = oftype(first(angularEdges),Inf)
    minAbsG = minD2

    println("\n===== Validating local angular monotonicity =====")
    for k in 1:Ntheta
        thetaI = endpoint_interval(R,angularEdges[k],angularEdges[k+1])
        zI = checked(r0I*exp(rectangle(zeroI,thetaI)))

        GI = compute_Kz_intval(Integrand_G,D6_Integrand_G,Qfun,zI,tolLocal; stats)
        GpI = compute_Kz_intval(IntegrandPrime_G,D6_IntegrandPrime_G,Qfun,zI,tolLocal; stats)
        GppI = compute_Kz_intval(IntegrandPrimePrime_G,D6_IntegrandPrimePrime_G,Qfun,zI,tolLocal; stats)

        gLower = modulus_lower(GI)
        if gLower <= 0
            paper_interval("Local panel $k angular interval",thetaI)
            paper_bound(R,"Local panel $k modulus lower bound",gLower,-1)
            error("Local angular panel $k did not certify G != 0.")
        end

        D2thetaI = two*(checked(abs(zI))^2*checked(abs(GpI))^2 -
                       real(checked(conj(GI)*(zI^2*GppI+zI*GpI))))
        dLower = lower(D2thetaI)
        if dLower <= 0
            paper_interval("Local panel $k angular interval",thetaI)
            paper_interval("Local panel $k angular curvature",D2thetaI)
            println("Integration panels through failure: accepted = $(stats.accepted[]); bisected = $(stats.bisected[]); branch rejections = $(stats.branch_failures[]).")
            error("Local angular positivity failed on panel $k of $Ntheta.")
        end
        minD2 = min(minD2,dLower)
        minAbsG = min(minAbsG,gLower)
        if k % 20 == 0 || k == Ntheta
            @printf("Validated %3d/%3d angular panels\n",k,Ntheta)
        end
    end

    paper_bound(R,"alpha (upper enclosure endpoint)",upper(alpha),1)
    paper_bound(R,"minimum D2 lower bound",minD2,-1)
    println("SUCCESS: |F| decreases strictly on the local circular arc.")

    milestone("Lemma 2.3: strict local angular monotonicity")

    # ======================================================================
    # PART 6: VALIDATED STRICT GLOBAL MAXIMUM ON THE REST OF GAMMA
    # ======================================================================
    # Gamma consists of |z|=r0, Re(z)>=-1, and Re(z)=-1, |z|<=r0.
    # Conjugation covers both lower pieces. inf(rhoI) is a rigorous lower
    # bound for the exact modulus at the saddle.

    saddleLower = lower(rhoI)
    saddleLower > 0 || error("No positive lower bound for the saddle modulus.")
    thetaEndI = checked(acos(-oneI/r0I))
    betaEndI = checked(sqrt(r0I^2-oneI))
    thetaEndUpper = upper(thetaEndI)
    betaEndUpper = upper(betaEndI)

    options = (initialPanels=128,maxDepth=22,maxPanels=100_000,localTol=int("1e-6"))
    println("\n===== Validating nonlocal contour bounds =====")
    paper_bound(R,"Saddle modulus lower bound",saddleLower,-1)

    # Start at the lower endpoint of alpha to include exact theta=0.2.
    arcInfo = arnold_validate_contour_piece(
        :arc,lower(alpha),thetaEndUpper,r0I,saddleLower,
        Integrand_G,D6_Integrand_G,Qfun,options; stats)
    milestone("Lemma 2.3: outer circular arc inequality")
    vertInfo = arnold_validate_contour_piece(
        :vertical,lower(zeroI),betaEndUpper,r0I,saddleLower,
        Integrand_G,D6_Integrand_G,Qfun,options; stats)
    arcInfo.maxUpper < saddleLower && vertInfo.maxUpper < saddleLower ||
        error("Strict global contour inequality not certified.")

    dText = "3.218e-12"   # Try the simple witness from the MATLAB driver.
    dI = int(dText)
    pD = Y + Z*dI^2 - dI
    fallbackWitness = !(lower(dI) > 0 && upper(dI) < r2 && upper(pD) < 0)
    if fallbackWitness
        pD = p_test
    end
    arcGap = int(saddleLower) - int(arcInfo.maxUpper)
    vertGap = int(saddleLower) - int(vertInfo.maxUpper)
    lower(arcGap) > 0 && lower(vertGap) > 0 ||
        error("Positive outward-rounded contour margins were not certified.")

    milestone("Lemma 2.3: vertical chord inequality and strict contour margins")

    println("\n===== BEGIN MORSE PAPER CERTIFICATE =====")
    println("Run completed $(Dates.now(Dates.UTC)) UTC")
    println("Julia $VERSION, $(Sys.MACHINE), $(Sys.KERNEL); backend $backend, $bits bits")
    println("IntervalArithmetic.jl $(Base.pkgversion(IA)); Arblib.jl $(Base.pkgversion(Arblib)); " *
            "FLINT_jll $(Base.pkgversion(Arblib.FLINT_jll)); MPFR $(Base.MPFR.version())")
    @printf("Elapsed wall time through proof inequalities: %.3f seconds\n",(time_ns()-proofClock)/1e9)
    @printf("\nNewton validation (section 4.1)\nReal center z_bar = %.17g (exact binary64 hex %016x)\n",
            z,reinterpret(UInt64,z))
    println("Disk for K'' evaluation: r_star = 1e-4")
    println("Panel tolerances for K, K', K'': 1e-16, 1e-6, 1e-7")
    paper_interval("K(z_bar)",real(Kz_int))
    paper_interval("K'(z_bar)",real(DKz_int))
    paper_bound(R,"sup |K''| on the r_star disk",modulus_upper(D2Kz_int),1)
    paper_bound(R,"Y",upper(Y),1)
    paper_bound(R,"Z",upper(Z),1)
    paper_bound(R,"1 - 4*Y*Z",lower(Delta),-1)
    if fallbackWitness
        paper_interval("Strict test radius d (interior witness)",int(r_test))
        println("Strict test radius d (exact rational) = $(Rational{BigInt}(r_test))")
    else
        println("Strict test radius d = $dText (exact decimal)")
    end
    paper_bound(R,"p(d) = Y + Z*d^2 - d",upper(pD),1)
    paper_bound(R,"Distance |r0 - z_bar|",r1,1)
    paper_bound(R,"Certified uniqueness radius",r2,-1)
    paper_bound(R,"Contraction factor on uniqueness disk",contractionBound,1)
    paper_bound(R,"Z*r_star",upper(Z*r_star),1)

    # Comparison only. The proof already passed with its own witness.
    paper_bound(R,"p(3.245e-12) (December manuscript comparison)",upper(manuscriptPD),1)

    println("\nSaddle and constants (Lemma 2.1 and Theorem 1.2)")
    println("Panel tolerance for G and K' on saddle interval: 1e-15")
    paper_interval("r0",r0I)
    paper_interval("G(r0)",G0I)
    paper_interval("K'(r0)",Kprime0I)
    paper_interval("omega",omegaI)
    paper_interval("rho",rhoI)
    paper_interval("C",CI)

    println("\nConsequences (Corollaries 1.1–1.2, Theorem 1.3 and Remarks 1–2)")
    paper_interval("4*rho",four*rhoI)
    paper_interval("4*rho/e^2",four*rhoI/exp(two))
    amplitudeI = four*sqrt(piI)*CI
    paper_interval("4*sqrt(pi)*C",amplitudeI)
    paper_interval("a = log(4*rho)-2",log(four*rhoI)-two)
    paper_interval("c = log(4*sqrt(pi)*C)",log(amplitudeI))
    paper_interval("r0*sqrt(rho)",prefactorI)
    paper_bound(R,"r0^2*rho (strictly below 225)",upper(squarePrefactorI),1)
    paper_bound(R,"100*rho (strictly below 77)",upper(int(100)*rhoI),1)

    println("\nLocal contour (Lemma 2.3, Algorithm 2)")
    println("alpha = 0.2; angular panels = $Ntheta; panel quadrature tolerance = 1e-6")
    paper_bound(R,"inf |G| on local arc",minAbsG,-1)
    paper_bound(R,"m = min_j inf D_j (lower bound for angular u'')",minD2,-1)

    println("\nNonlocal contour (Lemma 2.3, Algorithm 3)")
    println("Initial panels per piece = $(options.initialPanels); panel quadrature tolerance = 1e-6")
    paper_interval("End angle acos(-1/r0)",thetaEndI)
    paper_interval("Upper chord endpoint height sqrt(r0^2-1)",betaEndI)
    paper_bound(R,"M0 (saddle modulus lower bound)",saddleLower,-1)
    paper_bound(R,"U_arc (upper arc modulus bound)",arcInfo.maxUpper,1)
    paper_bound(R,"U_vert (upper chord modulus bound)",vertInfo.maxUpper,1)
    paper_bound(R,"M0 - U_arc",lower(arcGap),-1)
    paper_bound(R,"M0 - U_vert",lower(vertGap),-1)
    println("Piece       tested   bisected   accepted parameter panels")
    @printf("Outer arc   %6d   %8d   %8d\n",arcInfo.tested,arcInfo.splits,arcInfo.accepted)
    @printf("Chord       %6d   %8d   %8d\n",vertInfo.tested,vertInfo.splits,vertInfo.accepted)
    println("Completed quadratures = $(stats.calls[]); batches = $(stats.batches[])")
    println("Integration panels accepted = $(stats.accepted[]); bisected = $(stats.bisected[]); " *
            "branch rejections = $(stats.branch_failures[])")
    println("Quadratures abandoned for contour refinement = $(stats.refinement_failures[])")
    println("All interval validations succeeded.")
    println("===== END MORSE PAPER CERTIFICATE =====")
    # Reporting only: use the same outward decimal formatter as the certificate.
    enclosure(x) = "[" * paper_decimal(R,lower(x),-1) * ", " * paper_decimal(R,upper(x),1) * "]"
    bound(x,d) = (d < 0 ? ">= " : "<= ") * paper_decimal(R,x,d)
    # Widths are upper bounds from the printed outward endpoints, evaluated
    # exactly as decimal rationals by the comparison reporter.
    return [
        "Working precision (bits)" => string(bits),
        "Saddle r0" => enclosure(r0I),
        "Newton Y" => bound(upper(Y),1),
        "Newton Z" => bound(upper(Z),1),
        "Saddle isolation error" => bound(r1,1),
        "Phase curvature omega" => enclosure(omegaI),
        "rho" => enclosure(rhoI),
        "C" => enclosure(CI),
        "Arnold limit 4*rho" => enclosure(four*rhoI),
        "Local angular curvature" => bound(minD2,-1),
        "Saddle modulus" => bound(saddleLower,-1),
        "Outer arc maximum" => bound(arcInfo.maxUpper,1),
        "Vertical chord maximum" => bound(vertInfo.maxUpper,1),
        "Outer arc margin" => bound(lower(arcGap),-1),
        "Vertical chord margin" => bound(lower(vertGap),-1),
        "Accepted contour panels" => string(arcInfo.accepted+vertInfo.accepted),
        "Accepted quadrature panels" => string(stats.accepted[]),
        "Bisected quadrature panels" => string(stats.bisected[]),
        "Proof time (s, approximate)" => @sprintf("%.3f",(time_ns()-proofClock)/1e9)
    ]
end

# ==========================================================================
# LOCAL HELPER: ADAPTIVE GLOBAL CONTOUR VALIDATION
# ==========================================================================
function arnold_validate_contour_piece(piece,tStart,tEnd,r0I,saddleLower,
                                       Integrand,D6_Integrand,Qfun,opts; stats=nothing)
    R = typeof(r0I)
    edges = panel_edges(tStart,tEnd,opts.initialPanels)
    stackLeft = edges[1:end-1]
    stackRight = edges[2:end]
    stackDepth = zeros(Int,opts.initialPanels)
    maxUpper = zero(tStart)
    accepted = 0
    tested = 0
    splitCount = 0
    denominatorSplits = 0

    while !isempty(stackLeft)
        tested < opts.maxPanels || error("$piece: exceeded maximum parameter panels.")
        tL = pop!(stackLeft)
        tR = pop!(stackRight)
        dep = pop!(stackDepth)
        tested += 1

        T = endpoint_interval(R,tL,tR)
        if piece == :arc
            zI = checked(r0I*exp(rectangle(point(R,0),T)))
            denominator = r0I
        elseif piece == :vertical
            zI = checked(rectangle(point(R,-1),T))
            denominator = checked(abs(zI))
        else
            error("Unknown contour piece: $piece.")
        end

        mustSplit = false
        local thisUpper
        try
            GI = compute_Kz_intval(Integrand,D6_Integrand,Qfun,zI,opts.localTol; stats)
            # As in MATLAB, use the same native modulus enclosure for
            # the positive-lower-endpoint test and the denominator.
            absGI = checked(abs(GI))
            if lower(absGI) <= 0
                mustSplit = true
            else
                FI_denominator = checked(denominator*absGI^2)
                # The positive factors can produce a wider Arb product
                # ball containing zero. Bisect before attempting division.
                if lower(FI_denominator) <= 0
                    denominatorSplits += 1
                    mustSplit = true
                else
                    FI = point(R,1) / FI_denominator
                    thisUpper = upper(FI)
                    mustSplit = !(isfinite(thisUpper) && thisUpper < saddleLower)
                end
            end
        catch err
            # Only the three expected quadrature-refinement failures can
            # trigger contour refinement.
            err isa QuadratureRefinementError || rethrow()
            mustSplit = true
            if stats !== nothing
                stats.refinement_failures[] += 1
            end
        end

        if !mustSplit
            accepted += 1
            maxUpper = max(maxUpper,thisUpper)
            if accepted % 40 == 0
                println("$piece: accepted $accepted parameter panels")
            end
        else
            dep < opts.maxDepth ||
                error("$piece: inequality not certified after $dep bisections on [$tL,$tR].")
            midpoint = tL+(tR-tL)/2
            tL < midpoint < tR || error("$piece: contour parameter subdivision stalled.")
            push!(stackLeft,tL,midpoint)
            push!(stackRight,midpoint,tR)
            push!(stackDepth,dep+1,dep+1)
            splitCount += 1
        end
    end

    accepted == opts.initialPanels + splitCount && tested == accepted + splitCount ||
        error("$piece: invalid contour panel counts.")
    println("$piece: validated $accepted panels, $splitCount subdivisions.")
    paper_bound(R,"$piece maximum upper bound",maxUpper,1)
    println("$piece: bisections triggered by the full denominator check = $denominatorSplits.")
    return (; maxUpper,accepted,tested,splits=splitCount)
end

function panel_edges(tStart,tEnd,N)
    isfinite(tStart) && isfinite(tEnd) && tStart < tEnd ||
        error("Invalid contour parameter interval.")
    edges = collect(range(tStart,tEnd; length=N+1))
    edges[1], edges[end] = tStart,tEnd
    all(i -> edges[i] < edges[i+1],1:N) ||
        error("Contour parameter mesh does not have strictly increasing edges.")
    return edges
end

function paper_interval(label,x)
    R = typeof(x)
    lo = paper_decimal(R,lower(x),-1)
    hi = paper_decimal(R,upper(x),1)
    println("$label in [$lo, $hi]")
end

function paper_bound(R,label,x,direction)
    relation = direction < 0 ? ">=" : "<="
    println("$label $relation $(paper_decimal(R,x,direction))")
end

function paper_decimal(R,endpoint,direction)
    isfinite(endpoint) || error("Cannot report a nonfinite certificate endpoint.")
    candidate = endpoint
    while isfinite(candidate)
        str = @sprintf("%.45e",candidate)
        parsed = point(R,str)
        if (direction < 0 && upper(parsed) <= endpoint) ||
           (direction > 0 && lower(parsed) >= endpoint)
            return str
        end
        candidate = direction < 0 ? prevfloat(candidate) : nextfloat(candidate)
    end
    error("Could not format a finite outward decimal endpoint.")
end

function run_backend(backend,bits; progress=stdout, summary=Pair{String,String}[])
    clock = time_ns()
    try
        rows = with_backend(backend,bits) do R
            run_MorsePaperCertificate(R,backend,bits; progress)
        end
        append!(summary,rows)
        @printf("STATUS PASS %s %d bits (%.3f s including JIT)\n",
                backend,bits,(time_ns()-clock)/1e9)
        return true
    catch err
        @printf(stderr,"STATUS FAIL %s %d bits (%.3f s including JIT)\n",
                backend,bits,(time_ns()-clock)/1e9)
        showerror(stderr,err,catch_backtrace())
        println(stderr)
        return false
    end
end

include("proof_reporting.jl")

function main(args)
    length(args) <= 2 || error("Usage: run_MorsePaperCertificate.jl [IntervalArithmetic|Arb|both] [bits]")
    choice = isempty(args) ? backend : Symbol(args[1])
    if choice == :both
        length(args) == 1 || isempty(args) || error("Set both precisions at the top of the driver.")
        directory = mktempdir(pwd(); prefix="morse-certificates-",cleanup=false)
        ok = true
        summaries = []
        # Duplicate the original stdout before redirecting the certificate streams.
        # The independent handle keeps milestone output visible in terminals/notebooks.
        progress = open(Libc.dup(Base.RawFD(1)))
        try
            for (name,bits) in ((:IntervalArithmetic,interval_precision),(:Arb,arb_precision))
                path = joinpath(directory,"$(name)-$(bits).txt")
                summary = Pair{String,String}[]
                println("Starting $name ($bits bits); full transcript: $path")
                flush(stdout)
                passed = open(path,"w") do io
                    redirect_stdio(; stdout=io,stderr=io) do
                        run_backend(name,bits; progress,summary)
                    end
                end
                println("STATUS $(passed ? "PASS" : "FAIL") $name $bits bits | $path")
                push!(summary,"Proof status" => (passed ? "PASS" : "FAIL"))
                push!(summaries,("$(name) ($bits bits)",summary))
                ok &= passed
            end
        finally
            close(progress)
        end
        report_comparison(summaries; directory)
        return ok
    elseif choice in (:IntervalArithmetic,:Arb)
        bits = length(args) == 2 ? parse(Int,args[2]) :
               choice == :Arb ? arb_precision : interval_precision
        summary = Pair{String,String}[]
        passed = run_backend(choice,bits; summary)
        push!(summary,"Proof status" => (passed ? "PASS" : "FAIL"))
        report_comparison([("$(choice) ($bits bits)",summary)])
        return passed
    end
    error("Unknown backend: $choice.")
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS) ? 0 : 1)
end
