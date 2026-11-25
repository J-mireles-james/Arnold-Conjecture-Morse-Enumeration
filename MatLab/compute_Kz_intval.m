function Kz = compute_Kz_intval(Integrand, D6_Integrand, Qfun, z, tol)
%COMPUTE_KZ_INTVAL Batched validated Birkhoff-Young integration.
%
% Calling convention:
%   Kz = compute_Kz_intval(Integrand,D6_Integrand,Qfun,z,tol)
%
% Integrand(x,z), D6_Integrand(x,z), Qfun(x,z) must accept array x
% and return an array of matching size. z is a scalar (possibly a
% complex INTLAB interval), and tol is a positive finite double.
%
% The algorithm starts with a partition of [0,1], then adaptively
% bisects all panels which fail either the principal-square-root branch
% check or the sixth-derivative quadrature remainder test. Panels are
% checked in vectorized batches; the five quadrature nodes on each
% accepted panel are also evaluated together.
%
% Every mesh endpoint is a representable double treated as an exact real
% number; all mathematically relevant quantities are enclosed by INTLAB.
% The accepted panels form an exact partition of [0,1].
%
% NOTE: This uses dyadic adaptive refinement, not the sequential
% 1.25*h step proposal of the original routine.

if ~isscalar(tol) || ~isnumeric(tol) || ~isfinite(tol) || tol <= 0
    error('tol must be a positive, finite numeric scalar.');
end

% Tuning parameters: these affect speed, not the validity of enclosures.
numInitialPanels = 8;
batchSize = 128;

% Safeguards.
maxSteps = 1000000;
maxCuts = 200;

B = cintval(0,1);  % Rigorous complex unit disk.
radiusFactor = intval('1.001');
Integral = intval(0);

% Exact representable endpoints of an initial partition.
edges = linspace(0,1,numInitialPanels+1).';
activeLeft  = edges(1:end-1);
activeRight = edges(2:end);
activeDepth = zeros(numInitialPanels,1);

numSteps = 0;
numBranchFailures = 0;
numRejected = 0;
numBatches = 0;

while ~isempty(activeLeft)
    nActive = numel(activeLeft);
    nBatchesThisLevel = ceil(nActive/batchSize);

    % Store rejected-panel children; combine them only once per level.
    nextLeftParts  = cell(nBatchesThisLevel,1);
    nextRightParts = cell(nBatchesThisLevel,1);
    nextDepthParts = cell(nBatchesThisLevel,1);

    for ib = 1:nBatchesThisLevel
        j1 = (ib-1)*batchSize + 1;
        j2 = min(ib*batchSize,nActive);

        L = activeLeft(j1:j2);
        R = activeRight(j1:j2);
        depth = activeDepth(j1:j2);
        m = numel(L);
        numBatches = numBatches + 1;

        % Rigorous centers, half-widths, and complex disks.
        xL = intval(L);
        xR = intval(R);
        h = (xR-xL)./intval(2);
        c = (xL+xR)./intval(2);
        D = c + radiusFactor.*h.*B;

        % Test the principal-square-root branch for all panels at once.
        W = Qfun(D,z);
        if prod(size(W)) ~= m
            error('Qfun must return one value for each input panel.');
        end
        branchOK = (inf(real(W)) > 0) | ...
                   (inf(imag(W)) > 0) | ...
                   (sup(imag(W)) < 0);
        branchOK = branchOK(:);
        numBranchFailures = numBranchFailures + nnz(~branchOK);

        % Compute expensive sixth derivatives only on branch-safe panels.
        errBound = Inf(m,1);
        branchIdx = find(branchOK);
        if ~isempty(branchIdx)
            M = abs(D6_Integrand(D(branchIdx),z));
            if prod(size(M)) ~= numel(branchIdx)
                error('D6_Integrand must preserve the input array size.');
            end
            remBound = (h(branchIdx).^7./intval(1890)).*M(:);
            errBound(branchIdx) = sup(remBound);
        end

        accepted = branchOK & isfinite(errBound) & (errBound < tol);
        goodIdx = find(accepted);

        if ~isempty(goodIdx)
            % Five nodes per accepted panel, evaluated in ONE call.
            cg = c(goodIdx);
            hg = h(goodIdx);
            nodes = [cg, xL(goodIdx), xR(goodIdx), ...
                     cg+1i.*hg, cg-1i.*hg];
            values = Integrand(nodes,z);

            if ~isequal(size(values),size(nodes))
                error('Integrand must return a matrix of the same size as nodes.');
            end

            panelValues = (hg./intval(15)).*( ...
                  24.*values(:,1) ...
                + 4.*(values(:,2)+values(:,3)) ...
                - (values(:,4)+values(:,5)) );

            % Summing INTLAB intervals retains outward rounding. In
            % particular, DO NOT sum the double errBound first.
            panelErrors = sum(intval(errBound(goodIdx)));
            Integral = Integral + sum(panelValues(:)) + panelErrors.*B;

            numSteps = numSteps + numel(goodIdx);
            if numSteps > maxSteps
                error('Exceeded maximum total integration panels.');
            end
        end

        % Split rejected panels at shared, exact representable midpoints.
        badIdx = find(~accepted);
        numRejected = numRejected + numel(badIdx);

        if isempty(badIdx)
            nextLeftParts{ib}  = zeros(0,1);
            nextRightParts{ib} = zeros(0,1);
            nextDepthParts{ib} = zeros(0,1);
        else
            Lbad = L(badIdx);
            Rbad = R(badIdx);
            dbad = depth(badIdx);
            mid = Lbad + (Rbad-Lbad)./2;

            if any(mid <= Lbad | mid >= Rbad)
                error('Quadrature stalled while bisecting a panel.');
            end
            if any(dbad >= maxCuts)
                error('Exceeded maximum panel subdivisions; check analyticity.');
            end

            nextLeftParts{ib}  = [Lbad; mid];
            nextRightParts{ib} = [mid; Rbad];
            nextDepthParts{ib} = [dbad+1; dbad+1];
        end
    end

    activeLeft  = vertcat(nextLeftParts{:});
    activeRight = vertcat(nextRightParts{:});
    activeDepth = vertcat(nextDepthParts{:});
end

% Deliberately quiet: the main proof reports the certified bounds.
% Printing once per integral would produce thousands of lines.
Kz = Integral;
end
