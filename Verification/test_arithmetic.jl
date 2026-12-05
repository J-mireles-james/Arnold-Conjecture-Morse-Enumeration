using Test
include(joinpath(@__DIR__,"..","Julia","run_MorsePaperCertificate.jl"))

# Compare endpoints as exact binary rationals against exact test values.
function contains_exact(I,x)
    return Rational{BigInt}(lower(I)) <= x <= Rational{BigInt}(upper(I))
end

function check_arithmetic(R,bits)
    zeroI, oneI = point(R,0), point(R,1)
    @test precision(lower((point(R,2)+oneI)/point(R,3))) == bits
    for (decimal,exact) in (("0.2",1//5),("1.001",1001//1000),("1e-4",1//10_000),
                            ("1e-16",1//10^16))
        @test contains_exact(point(R,decimal),exact)
    end
    binary64 = reinterpret(Float64,0x4030561bbeca5adf)
    @test lower(point(R,binary64)) == binary64 == upper(point(R,binary64))

    B = unit_disk_rectangle(R)
    for side in (real(B),imag(B))
        @test lower(side) <= -1 < 1 <= upper(side)
    end
    radius = point(R,"1.001")
    neighborhood = checked(point(R,3) + radius*B)
    @test contains_exact(real(neighborhood),1999//1000)
    @test contains_exact(imag(neighborhood),1001//1000)

    z = rectangle(point(R,3),point(R,4))
    @test branch_safe(z)
    for (output,re,im) in ((sqrt(z),2,1),(inv(z),3//25,-4//25),(conj(z),3,-4),
                            (exp(rectangle(zeroI,point(R,2)*atan(oneI))),0,1))
        checked(output)
        @test contains_exact(real(output),re)
        @test contains_exact(imag(output),im)
    end
    @test modulus_lower(z) <= 5 <= modulus_upper(z)
    @test branch_safe(rectangle(-oneI,oneI))
    @test branch_safe(rectangle(-oneI,-oneI))
    @test !branch_safe(rectangle(-oneI,endpoint_interval(R,-1,1)))
    @test_throws ErrorException checked(inv(rectangle(zeroI,zeroI)))

    # At x=0, z=1 the integrand values follow directly from Q=1.
    # The sixth derivatives are exact integer coefficients times 6!,
    # obtained by expanding the binomial series of the principal branch.
    f = defineFunctions_ArnoldProblem_vectorized_intval()
    vals = (1,0,0,1,0,0)
    dvals = (28710,149715,644490,328140,1738125,7613730)
    for (k,i) in enumerate((1,2,3,7,8,9))
        x = reshape([rectangle(zeroI,zeroI)],1,1)
        z = rectangle(oneI,zeroI)
        y, d = f[i](x,z), f[i+3](x,z)
        @test size(y) == size(d) == (1,1)
        @test contains_exact(real(checked(only(y))),vals[k])
        @test contains_exact(real(checked(only(d))),dvals[k])
        @test contains_exact(imag(checked(only(y))),0)
        @test contains_exact(imag(checked(only(d))),0)
    end

    endpoint = upper(point(R,"0.2"))
    @test lower(point(R,paper_decimal(R,endpoint,1))) >= endpoint
    @test upper(point(R,paper_decimal(R,endpoint,-1))) <= endpoint
end

for (backend,bits) in ((:IntervalArithmetic,53),(:Arb,64),(:Arb,128),(:IntervalArithmetic,128))
    @testset "$backend $bits bits" begin
        with_backend(backend,bits) do R
            check_arithmetic(R,bits)
        end
    end
end
