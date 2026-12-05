# Batched validated Birkhoff–Young integration.
#
# Integrand, D6_Integrand and Qfun accept arrays x and return arrays of
# matching shape. z is a scalar enclosure, and tol encloses a positive
# exact decimal tolerance. Mesh endpoints are exact binary64 numbers.
#
# Start with a partition of [0,1]. Bisect all panels that fail the branch
# check or the sixth-derivative remainder test. Evaluate the five nodes
# for each accepted batch together.

struct QuadratureRefinementError <: Exception
    message::String
end
Base.showerror(io::IO, err::QuadratureRefinementError) = print(io,err.message)

function compute_Kz_intval(Integrand,D6_Integrand,Qfun,z,tol; stats=nothing)
    lower(tol) > 0 || error("tol must be positive and finite.")
    Rtype = real_type(typeof(z))

    # Tuning parameters.
    numInitialPanels = 8
    batchSize = 128

    # Safeguards.
    maxSteps = 1_000_000
    maxCuts = 200

    B = unit_disk_rectangle(Rtype)
    radiusFactor = point(Rtype,"1.001")
    Integral = point(Rtype,0)
    two = point(Rtype,2)
    tolLower = lower(tol)

    # Exact representable endpoints of an initial partition.
    edges = collect(range(0.0,1.0; length=numInitialPanels+1))
    activeLeft = edges[1:end-1]
    activeRight = edges[2:end]
    activeDepth = zeros(Int,numInitialPanels)

    numSteps = 0
    numBranchFailures = 0
    numRejected = 0
    numBatches = 0

    while !isempty(activeLeft)
        nActive = length(activeLeft)
        nBatchesThisLevel = cld(nActive,batchSize)

        # Store rejected-panel children, combining them once per level.
        nextLeftParts = Vector{Vector{Float64}}(undef,nBatchesThisLevel)
        nextRightParts = similar(nextLeftParts)
        nextDepthParts = Vector{Vector{Int}}(undef,nBatchesThisLevel)

        for ib in 1:nBatchesThisLevel
            j1 = (ib-1)*batchSize + 1
            j2 = min(ib*batchSize,nActive)
            L = activeLeft[j1:j2]
            R = activeRight[j1:j2]
            depth = activeDepth[j1:j2]
            m = length(L)
            numBatches += 1

            # Rigorous centers, half-widths, and rectangles covering disks.
            xL = point.(Rtype,L)
            xR = point.(Rtype,R)
            h = (xR .- xL) ./ two
            c = (xL .+ xR) ./ two
            D = c .+ radiusFactor .* h .* B

            # Test the principal square-root branch for the entire batch.
            W = Qfun(D,z)
            size(W) == size(D) || error("Qfun must preserve the input array size.")
            branchOK = branch_safe.(W)
            numBranchFailures += count(!,branchOK)

            # Compute sixth derivatives only on branch-safe panels.
            errBound = fill(oftype(tolLower,Inf),m)
            branchIdx = findall(branchOK)
            if !isempty(branchIdx)
                derivatives = D6_Integrand(D[branchIdx],z)
                length(derivatives) == length(branchIdx) ||
                    error("D6_Integrand must preserve the input array size.")
                for (i,derivative) in zip(branchIdx,derivatives)
                    # A nonfinite derivative enclosure on a candidate
                    # panel does not bound the error. Refine that panel.
                    candidate_isfinite(derivative) || continue
                    M = checked(abs(derivative))
                    remBound = (h[i]^7 / point(Rtype,1890)) * M
                    candidate_isfinite(remBound) || continue
                    errBound[i] = upper(remBound)
                end
            end

            accepted = branchOK .& isfinite.(errBound) .& (errBound .< tolLower)
            goodIdx = findall(accepted)
            if !isempty(goodIdx)
                # Five nodes per accepted panel, evaluated in one call.
                cg = c[goodIdx]
                hg = h[goodIdx]
                ihg = rectangle.(point(Rtype,0),hg)
                nodes = hcat(cg,xL[goodIdx],xR[goodIdx],cg .+ ihg,cg .- ihg)
                values = Integrand(nodes,z)
                size(values) == size(nodes) ||
                    error("Integrand must preserve the size of the node matrix.")
                foreach(checked,values)

                panelValues = (hg ./ point(Rtype,15)) .* (
                      point(Rtype,24) .* values[:,1]
                    .+ point(Rtype,4) .* (values[:,2] .+ values[:,3])
                    .- (values[:,4] .+ values[:,5]))
                foreach(checked,panelValues)

                # Sum the error endpoints in interval arithmetic.
                panelErrors = sum(point.(Rtype,errBound[goodIdx]))
                Integral = checked(Integral + sum(panelValues) + panelErrors * B)

                numSteps += length(goodIdx)
                numSteps <= maxSteps ||
                    throw(QuadratureRefinementError("Exceeded maximum total integration panels."))
            end

            # Split at shared, exact representable midpoints.
            badIdx = findall(!,accepted)
            numRejected += length(badIdx)
            if isempty(badIdx)
                nextLeftParts[ib] = Float64[]
                nextRightParts[ib] = Float64[]
                nextDepthParts[ib] = Int[]
            else
                Lbad, Rbad, dbad = L[badIdx], R[badIdx], depth[badIdx]
                mid = Lbad .+ (Rbad .- Lbad) ./ 2
                all((Lbad .< mid) .& (mid .< Rbad)) ||
                    throw(QuadratureRefinementError("Quadrature stalled while bisecting a panel."))
                all(dbad .< maxCuts) ||
                    throw(QuadratureRefinementError("Exceeded maximum panel subdivisions; check analyticity."))

                nextLeftParts[ib] = vcat(Lbad,mid)
                nextRightParts[ib] = vcat(mid,Rbad)
                nextDepthParts[ib] = vcat(dbad .+ 1,dbad .+ 1)
            end
        end

        activeLeft = vcat(nextLeftParts...)
        activeRight = vcat(nextRightParts...)
        activeDepth = vcat(nextDepthParts...)
    end

    numSteps == numInitialPanels + numRejected ||
        error("Invalid accepted integration panel count.")
    if stats !== nothing
        stats.calls[] += 1
        stats.accepted[] += numSteps
        stats.bisected[] += numRejected
        stats.branch_failures[] += numBranchFailures
        stats.batches[] += numBatches
    end
    return Integral
end
