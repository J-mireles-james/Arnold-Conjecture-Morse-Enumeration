%==========================================================================
% COMPUTER-ASSISTED PROOF: ARNOLD'S MORSE ENUMERATION ASYMPTOTICS
%==========================================================================
%
% Required local files (all in the same folder):
%   1. run_MorsePaperCertificate.m                   (this script)
%   2. defineFunctions_ArnoldProblem_vectorized_intval.m
%   3. compute_Kz_intval.m
%
% External dependency: INTLAB (Siegfried Rump) on the MATLAB path.
% MATLAB built-in integral() supplies the PRELIMINARY, NONRIGOROUS Newton
% approximation. No Chebyshev library, Symbolic Math Toolbox or separate
% optimization package is needed.
%
% All mathematical claims are validated afterward using interval arithmetic:
%   A. Existence, local uniqueness and nondegeneracy of r0, K(r0)=0
%   B. Rigorous enclosures of omega, rho and C
%   C. Positivity of d^2/dtheta^2 |G(r0*exp(i*theta))|^2 on [0,0.2]
%   D. Strict global modulus comparison on the rest of the contour
%
% Q(x,z) = 1+(2*x-x^2)*z+x^4*z^2/4
% G(z)   = integral_0^1 Q(x,z)^(-1/2) dx
% K(z)   = G(z)+2*z*G'(z)
% F(z)   = 1/(z*G(z)^2)
%
% Intended for MATLAB R2016b or newer, with INTLAB installed.
% After success, copy the entire BEGIN/END MORSE PAPER CERTIFICATE block.
%==========================================================================

clearvars
fprintf('Running the Morse paper certificate driver.\n');
format long e

% Optional if MATLAB does not list INTLAB in ver: enter the version from
% the startup banner here, or append it to the transcript after the run.
intlabRelease = '';
if isempty(intlabRelease)
    packages = ver;
    kIntlab = find(~cellfun('isempty',regexpi({packages.Name}, ...
        '^INTLAB(\W|$)','once')),1);
    if isempty(kIntlab)
        intlabRelease = 'unavailable from ver (append version from startup banner)';
    else
        intlabRelease = packages(kIntlab).Version;
    end
end

try
    testInterval = intval(1); %#ok<NASGU>
    testDisk = cintval(0,1); %#ok<NASGU>
catch
    error('INTLAB is not available. Start INTLAB and try again.');
end

[Integrand_G, ...
 IntegrandPrime_G, ...
 IntegrandPrimePrime_G, ...
 D6_Integrand_G, ...
 D6_IntegrandPrime_G, ...
 D6_IntegrandPrimePrime_G, ...
 Integrand_K, ...
 Integrand_DK, ...
 Integrand_DDK, ...
 D6_Integrand_K, ...
 D6_Integrand_DK, ...
 D6_Integrand_DDK] = defineFunctions_ArnoldProblem_vectorized_intval(1);

% The inclusion integrator uses this polynomial to certify that the
% principal square-root branch is analytic on every integration disk.
Qfun = @(x,z) intval(1) + ...
    (intval(2).*x - x.^2).*z + (x.^4.*z.^2)./intval(4);

proofClock = tic;
% Per-integration-panel tolerances used below.
tolK = 1e-16;
tolDK = 1e-6;
tolDDK = 1e-7;
tolConstants = 1e-15;
tolLocal = 1e-5;

%==========================================================================
% PART 1: PRELIMINARY FLOATING-POINT NEWTON ITERATION (NOT A PROOF)
%==========================================================================
%
% A high-accuracy approximation is enough: rigorous K, K', and K''
% enclosures in Parts 2-3 independently validate the actual saddle point.
% For positive z the integrands are smooth and real on [0,1].

quadAbsTol = 1e-14;
quadRelTol = 5e-14;
maxNewton = 10;

Kfloat = @(zz) integral(@(x) Integrand_K(x,zz), 0, 1, ...
    'AbsTol',quadAbsTol,'RelTol',quadRelTol);
DKfloat = @(zz) integral(@(x) Integrand_DK(x,zz), 0, 1, ...
    'AbsTol',quadAbsTol,'RelTol',quadRelTol);

z = 16.0;
for j = 1:maxNewton
    kval = Kfloat(z);
    dkval = DKfloat(z);
    if ~isfinite(kval) || ~isfinite(dkval) || dkval == 0
        error('Preliminary floating-point Newton evaluation failed.');
    end

    znew = z - kval/dkval;
    if ~isfinite(znew) || znew <= 0
        error('Preliminary Newton iteration left the positive real axis.');
    end
    fprintf('Floating Newton %2d: z = %.17g, |K| = %.3e\n', ...
            j,znew,abs(kval));

    if abs(znew-z) <= 1e-14*max(1,abs(znew))
        z = znew;
        break;
    end
    z = znew;
end

% Evaluate the actual floating-point residual at the final iterate.
floatResidual = Kfloat(z);
fprintf('\n===== Preliminary approximation (NONRIGOROUS) =====\n');
fprintf('z                    = %.17g\n',z);
fprintf('K(z), floating point = %.17e\n',floatResidual);
if ~isfinite(floatResidual) || abs(floatResidual) > 1e-11
    error('Preliminary Newton solve is insufficiently accurate.');
end

% The floating-point z is treated as an exact representable input for
% the subsequent interval evaluation. All errors are validated below.
z_bar = real(intval(z));

%==========================================================================
% PART 2: RIGOROUS EVALUATION OF K, K', AND K''
%==========================================================================

Kz_int = compute_Kz_intval( ...
    Integrand_K,D6_Integrand_K,Qfun,z_bar,tolK);

DKz_int = compute_Kz_intval( ...
    Integrand_DK,D6_Integrand_DK,Qfun,z_bar,tolDK);

if inf(abs(DKz_int)) <= 0
    error('Could not exclude 0 from the enclosure of K''(z_bar).');
end

% Exact inverse derivative a=1/K'(z_bar), rigorously enclosed.
a = 1./DKz_int;

r_star = intval('1e-4');
B = cintval(0,1);
D2Kz_int = compute_Kz_intval( ...
    Integrand_DDK,D6_Integrand_DDK,Qfun, ...
    z_bar + r_star.*B,tolDDK);

%==========================================================================
% PART 3: NEWTON-KANTOROVICH VALIDATION
%==========================================================================
%
%   Y >= |a*K(z_bar)|
%   Z >= |a|*sup_{z in B(z_bar,r_star)} |K''(z)|
%   p(r)=Z*r^2-r+Y
%
% Supremum endpoints are EXACT stored representable upper bounds.

Y = intval(sup(abs(a.*Kz_int)));
Z = intval(sup(abs(a.*D2Kz_int)));
Delta = intval(1) - intval(4).*Y.*Z;

if inf(Delta) <= 0 || inf(Z) <= 0
    error('Newton-Kantorovich discriminant/positivity check failed.');
end

sqrtDelta = sqrt(Delta);
% Stable formula for the SMALL root; r1 is a rigorous upper bound.
r1 = sup((intval(2).*Y)./(intval(1)+sqrtDelta));
% The larger root and r_star limit the uniqueness disk.
r_plus = (intval(1)+sqrtDelta)./(intval(2).*Z);
r2 = min(inf(r_plus), inf(r_star));
contractionBound = sup(Z.*intval(r2));

if ~(r1 > 0 && r1 < r2 && contractionBound < 1)
    error('Could not certify existence and isolation of the saddle point.');
end

% A separate STRICT radii-polynomial check at an interior radius.
r_test = r1 + (r2-r1)/2;
p_test = Z.*intval(r_test).^2 - intval(r_test) + Y;
if ~(sup(p_test) < 0)
    error('Strict negativity of the radii polynomial not certified.');
end

fprintf('\n===== Newton-Kantorovich validation =====\n');
fprintf('Y upper bound                = %.17e\n',sup(Y));
fprintf('Z upper bound                = %.17e\n',sup(Z));
fprintf('1-4YZ lower bound            = %.17e\n',inf(Delta));
fprintf('Small root upper bound r1    = %.17e\n',r1);
fprintf('Uniqueness radius r2         = %.17e\n',r2);
fprintf('Contraction bound            = %.17e\n',contractionBound);
fprintf('p(r_test) upper bound        = %.17e\n',sup(p_test));
fprintf('SUCCESS: K has one zero in B(z_bar,r2), lying in B(z_bar,r1).\n');

% Since K is real on the real axis and the disk is conjugation invariant,
% uniqueness proves that the zero r0 is REAL.
r0_ball = cintval(mid(z_bar),r1);
r0I = real(r0_ball);
if inf(r0I) <= 0
    error('Saddle-point enclosure is not strictly positive.');
end

% Additional check of nondegeneracy from the broad Newton disk.
DK_upperI = real(DKz_int) + intval(r1).*abs(D2Kz_int);
if sup(DK_upperI) >= 0
    error('Could not validate K''(r0)<0 via the Newton disk.');
end
fprintf('\n===== Nondegeneracy validation =====\n');
fprintf('K''(r0) upper bound (coarse) = %.17e\n',sup(DK_upperI));

%==========================================================================
% PART 4: VALIDATED ASYMPTOTIC CONSTANTS
%==========================================================================
%
% rho   = 1/(r0*G(r0)^2)
% omega = -K'(r0)/(r0*G(r0))
% C     = 1/sqrt(-8*pi*r0*G(r0)*K'(r0))

G0I = real(compute_Kz_intval( ...
    Integrand_G,D6_Integrand_G,Qfun,r0I,tolConstants));

Kprime0I = real(compute_Kz_intval( ...
    Integrand_DK,D6_Integrand_DK,Qfun,r0I,tolConstants));

if inf(G0I) <= 0 || sup(Kprime0I) >= 0
    error('Signs G(r0)>0 and K''(r0)<0 not both certified.');
end

rhoI = intval(1)./(r0I.*G0I.^2);
omegaI = -Kprime0I./(r0I.*G0I);
if inf(omegaI) <= 0
    error('The saddle point is not certified nondegenerate.');
end

% Obtain pi as a validated real interval, not as a rounded double.
piI = intval(4).*atan(intval(1));
CI = intval(1)./sqrt( ...
    intval(8).*piI.*r0I.*G0I.*(-Kprime0I));

% Endpoint comparisons used in Theorem 1.2 and Remark 2.
prefactorI = r0I.*sqrt(rhoI);
squarePrefactorI = r0I.^2.*rhoI;
if ~(inf(r0I) > 1 && sup(squarePrefactorI) < 225 && ...
        sup(intval(100).*rhoI) < 77)
    error('The endpoint comparisons for the non-asymptotic bound failed.');
end

%==========================================================================
% PART 5: STRICT LOCAL ANGULAR MONOTONICITY
%==========================================================================
%
% u_r(theta)=|G(r*exp(i*theta))|^2
% u_r''(theta) = 2*( |z|^2|G'(z)|^2
%                    - Re(conj(G(z))*(z^2 G''(z)+z G'(z))) ).
% The actual r0 is real in r0I, and u_r'(0)=0 by real symmetry.

alpha = intval('0.2');
Ntheta = 100;
angularEdges = linspace(0,sup(alpha),Ntheta+1);
minD2 = Inf;
minAbsG = Inf;

fprintf('\n===== Validating local angular monotonicity =====\n');
for k = 1:Ntheta
    thetaI = infsup(angularEdges(k), angularEdges(k+1));
    zI = r0I.*exp(1i.*thetaI);

    GI = compute_Kz_intval( ...
        Integrand_G,D6_Integrand_G,Qfun,zI,tolLocal);
    GpI = compute_Kz_intval( ...
        IntegrandPrime_G,D6_IntegrandPrime_G,Qfun,zI,tolLocal);
    GppI = compute_Kz_intval( ...
        IntegrandPrimePrime_G,D6_IntegrandPrimePrime_G,Qfun,zI,tolLocal);

    gLower = inf(abs(GI));
    if ~(gLower > 0)
        error('Local angular panel %d did not certify G~=0.',k);
    end

    D2thetaI = 2.*(abs(zI).^2.*abs(GpI).^2 ...
        - real(conj(GI).*(zI.^2.*GppI+zI.*GpI)));
    dLower = inf(D2thetaI);
    if ~(dLower > 0)
        error('Local angular positivity failed on panel %d.',k);
    end
    minD2 = min(minD2,dLower);
    minAbsG = min(minAbsG,gLower);

    if mod(k,20)==0 || k==Ntheta
        fprintf('Validated %3d/%3d angular panels\n',k,Ntheta);
    end
end

fprintf('alpha                 = %.17g\n',sup(alpha));
fprintf('minimum D2 lower bound= %.17e\n',minD2);
fprintf('SUCCESS: |H| decreases strictly on [0,alpha].\n');

%==========================================================================
% PART 6: VALIDATED STRICT GLOBAL MAXIMUM ON THE REST OF GAMMA
%==========================================================================
%
% Gamma consists of |z|=r0, Re(z)>=-1, and Re(z)=-1, |z|<=r0.
% By conjugation, only the UPPER circular arc and UPPER vertical segment
% need to be checked outside the local neighborhood.
%
% The saddle point modulus is rho=1/(r0*G(r0)^2), so inf(rhoI) is a
% RIGOROUS lower bound for the exact value |F(r0)|.

saddleLower = inf(rhoI);
if ~(saddleLower>0)
    error('No positive lower bound for the saddle modulus.');
end

thetaEndI = acos(-intval(1)./r0I);
betaEndI = sqrt(r0I.^2-intval(1));
thetaEndUpper = sup(thetaEndI);
betaEndUpper = sup(betaEndI);

options.initialPanels = 128;
options.maxDepth = 22;
options.maxPanels = 100000;
options.localTol = 1e-6;

fprintf('\n===== Validating nonlocal contour bounds =====\n');
fprintf('Saddle modulus lower bound = %.17e\n',saddleLower);

% Start at the lower endpoint of the enclosure of 0.2 so the outer bound
% holds on the closed arc specified in the paper, including exact theta=0.2.
arcInfo = arnold_validate_contour_piece( ...
    'arc',inf(alpha),thetaEndUpper,r0I,saddleLower, ...
    Integrand_G,D6_Integrand_G,Qfun,options);

vertInfo = arnold_validate_contour_piece( ...
    'vertical',0,betaEndUpper,r0I,saddleLower, ...
    Integrand_G,D6_Integrand_G,Qfun,options);

if ~(arcInfo.maxUpper < saddleLower && ...
     vertInfo.maxUpper < saddleLower)
    error('Strict global contour inequality not certified.');
end

% Prefer the simple decimal witness in section 4.1 when this run verifies
% it. Otherwise report the strict interior witness already checked above.
dText = '3.218e-12';
dI = intval(dText);
pD = Y + Z.*dI.^2 - dI;
if ~(inf(dI) > 0 && sup(dI) < r2 && sup(pD) < 0)
    dText = sprintf('%.17g (exact binary64 hex %s)',r_test,num2hex(r_test));
    pD = p_test;
end
arcGap = intval(saddleLower) - intval(arcInfo.maxUpper);
vertGap = intval(saddleLower) - intval(vertInfo.maxUpper);

fprintf('\n===== BEGIN MORSE PAPER CERTIFICATE =====\n');
fprintf('Run completed %s (local time)\n',datestr(now,31));
fprintf('MATLAB %s (release %s), %s\n',version,version('-release'),computer);
fprintf('INTLAB version: %s\n',intlabRelease);
fprintf('Elapsed time: %.2f minutes\n',toc(proofClock)/60);

fprintf('\nNewton validation (section 4.1)\n');
fprintf('Real center z_bar = %.17g (exact binary64 hex %s)\n',z,num2hex(z));
fprintf('Disk for K'''' evaluation: r_star = 1e-4\n');
fprintf('Panel tolerances for K, K'', K'''': %.0e, %.0e, %.0e\n',tolK,tolDK,tolDDK);
paper_interval('K(z_bar)',real(Kz_int));
paper_interval('K''(z_bar)',real(DKz_int));
paper_bound('sup |K''''| on the r_star disk',sup(abs(D2Kz_int)),1);
paper_bound('Y',sup(Y),1);
paper_bound('Z',sup(Z),1);
paper_bound('1 - 4*Y*Z',inf(Delta),-1);
fprintf('Strict test radius d = %s\n',dText);
paper_bound('p(d) = Y + Z*d^2 - d',sup(pD),1);
paper_bound('Distance |r0 - z_bar|',r1,1);
paper_bound('Certified uniqueness radius',r2,-1);
paper_bound('Contraction factor on uniqueness disk',contractionBound,1);
paper_bound('Z*r_star',sup(Z.*r_star),1);

fprintf('\nSaddle and constants (Lemma 2.1 and Theorem 1.1)\n');
fprintf('Panel tolerance for G and K'' on saddle interval: %.0e\n',tolConstants);
paper_interval('r0',r0I);
paper_interval('G(r0)',G0I);
paper_interval('K''(r0)',Kprime0I);
paper_interval('omega',omegaI);
paper_interval('rho',rhoI);
paper_interval('C',CI);

fprintf('\nConsequences (Corollaries 1.1-1.2, Theorem 1.2 and Remarks 1-2)\n');
paper_interval('4*rho',4.*rhoI);
paper_interval('4*rho/e^2',4.*rhoI./exp(intval(2)));
amplitudeI = 4.*sqrt(piI).*CI;
paper_interval('4*sqrt(pi)*C',amplitudeI);
paper_interval('a = log(4*rho)-2',log(4.*rhoI)-2);
paper_interval('c = log(4*sqrt(pi)*C)',log(amplitudeI));
paper_interval('r0*sqrt(rho)',prefactorI);
paper_bound('r0^2*rho (strictly below 225)',sup(squarePrefactorI),1);
paper_bound('100*rho (strictly below 77)',sup(100.*rhoI),1);

fprintf('\nLocal contour (Lemma 2.3, Algorithm 2)\n');
fprintf('alpha = 0.2; angular panels = %d; panel quadrature tolerance = %.0e\n', ...
        Ntheta,tolLocal);
paper_bound('inf |G| on local arc',minAbsG,-1);
paper_bound('m = min_j inf D_j (lower bound for angular u'''')',minD2,-1);

fprintf('\nNonlocal contour (Lemma 2.3, Algorithm 3)\n');
fprintf('Initial panels per piece = %d; panel quadrature tolerance = %.0e\n', ...
        options.initialPanels,options.localTol);
paper_interval('End angle acos(-1/r0)',thetaEndI);
paper_interval('Upper chord endpoint height sqrt(r0^2-1)',betaEndI);
paper_bound('M0 (saddle modulus lower bound)',saddleLower,-1);
paper_bound('U_arc (upper arc modulus bound)',arcInfo.maxUpper,1);
paper_bound('U_vert (upper chord modulus bound)',vertInfo.maxUpper,1);
paper_bound('M0 - U_arc',inf(arcGap),-1);
paper_bound('M0 - U_vert',inf(vertGap),-1);
fprintf('Piece       tested   bisected   accepted parameter panels\n');
fprintf('Outer arc   %6d   %8d   %8d\n',arcInfo.tested,arcInfo.splits,arcInfo.accepted);
fprintf('Chord       %6d   %8d   %8d\n',vertInfo.tested,vertInfo.splits,vertInfo.accepted);
fprintf('All interval validations succeeded.\n');
fprintf('===== END MORSE PAPER CERTIFICATE =====\n');

%==========================================================================
% LOCAL HELPER: ADAPTIVE GLOBAL CONTOUR VALIDATION
%==========================================================================
function info = arnold_validate_contour_piece( ...
    piece,tStart,tEnd,r0I,saddleLower,Integrand,D6_Integrand,Qfun,opts)

    if ~(tEnd > tStart && isfinite(tStart) && isfinite(tEnd))
        error('Invalid contour parameter interval.');
    end

    edges = linspace(tStart,tEnd,opts.initialPanels+1);
    stackLeft = edges(1:end-1);
    stackRight = edges(2:end);
    stackDepth = zeros(size(stackLeft));

    maxUpper = 0;
    accepted = 0;
    tested = 0;
    splitCount = 0;

    while ~isempty(stackLeft)
        if tested >= opts.maxPanels
            error('%s: exceeded maximum parameter panels.',piece);
        end
        i = numel(stackLeft);
        tL = stackLeft(i);
        tR = stackRight(i);
        dep = stackDepth(i);
        stackLeft(i) = [];
        stackRight(i) = [];
        stackDepth(i) = [];
        tested = tested+1;

        T = infsup(tL,tR);
        if strcmp(piece,'arc')
            zI = r0I.*exp(1i.*T);
            denominator = r0I;
        elseif strcmp(piece,'vertical')
            zI = intval(-1)+1i.*T;
            denominator = abs(zI);
        else
            error('Unknown contour piece: %s.',piece);
        end

        % Some wide parameter balls can make a branch test inconclusive;
        % refine the parameter interval instead of claiming a bound.
        mustSplit = false;
        try
            GI = compute_Kz_intval( ...
                Integrand,D6_Integrand,Qfun,zI,opts.localTol);
            if inf(abs(GI)) <= 0
                mustSplit = true;
            else
                FI = intval(1)./(denominator.*abs(GI).^2);
                thisUpper = sup(FI);
                mustSplit = ~(isfinite(thisUpper) && thisUpper<saddleLower);
            end
        catch ME
            % Only expected quadrature-refinement failures may trigger
            % contour-parameter refinement. All other errors are rethrown.
            msg = ME.message;
            if contains(msg,'Exceeded maximum panel subdivisions') || ...
               contains(msg,'Exceeded maximum total integration panels') || ...
               contains(msg,'Quadrature stalled')
                mustSplit = true;
            else
                rethrow(ME);
            end
        end

        if ~mustSplit
            accepted = accepted+1;
            maxUpper = max(maxUpper,thisUpper);
            if mod(accepted,40)==0
                fprintf('%s: accepted %d parameter panels\n',piece,accepted);
            end
        else
            if dep>=opts.maxDepth
                error('%s: inequality not certified after %d bisections.', ...
                      piece,dep);
            end
            midpoint = tL+(tR-tL)/2;
            if ~(midpoint>tL && midpoint<tR)
                error('%s: contour parameter subdivision stalled.',piece);
            end
            stackLeft = [stackLeft,tL,midpoint]; %#ok<AGROW>
            stackRight = [stackRight,midpoint,tR]; %#ok<AGROW>
            stackDepth = [stackDepth,dep+1,dep+1]; %#ok<AGROW>
            splitCount = splitCount+1;
        end
    end

    info.maxUpper = maxUpper;
    info.accepted = accepted;
    info.tested = tested;
    info.splits = splitCount;
    fprintf('%s: validated %d panels, %d subdivisions; max upper = %.17e\n', ...
            piece,accepted,splitCount,maxUpper);
end


function paper_interval(label,x)
    fprintf('%s in [%s, %s]\n',label, ...
        paper_decimal(inf(x),-1),paper_decimal(sup(x),1));
end

function paper_bound(label,x,direction)
    if direction < 0
        relation = '>=';
    else
        relation = '<=';
    end
    fprintf('%s %s %s\n',label,relation,paper_decimal(x,direction));
end

function str = paper_decimal(endpoint,direction)
    % A round-to-nearest decimal can point into an enclosure. Certify the
    % printed decimal itself by reading it back as an INTLAB interval.
    if ~isfinite(endpoint)
        error('Cannot report a nonfinite certificate endpoint.');
    end
    candidate = endpoint;
    while isfinite(candidate)
        str = sprintf('%.16e',candidate);
        parsed = intval(str);
        if (direction < 0 && sup(parsed) <= endpoint) || ...
           (direction > 0 && inf(parsed) >= endpoint)
            return
        end
        candidate = candidate + direction*eps(candidate);
    end
    error('Could not format a finite outward decimal endpoint.');
end
