# Vectorized integrands and their exact sixth x-derivatives for Arnold's
# Morse-function enumeration problem. Each returned function f(x,z)
# accepts scalar or array x and scalar z or arrays of compatible sizes.
# The historical input a is retained. It is unused in the integrands.
#
# Q(x,z) = 1+(2*x-x^2)*z+x^4*z^2/4, G(z) = integral Q^(-1/2) dx.
# K(z) = G(z)+2*z*G'(z). Prime/D/DD denote z-derivatives; D6 denotes
# the SIXTH x-derivative, holding z fixed. Quadrature checks the
# principal branch on every derivative neighborhood.

function defineFunctions_ArnoldProblem_vectorized_intval(a=1)
    Integrand_G              = (x,z) -> arnold_value(x,z,1)
    IntegrandPrime_G         = (x,z) -> arnold_value(x,z,2)
    IntegrandPrimePrime_G    = (x,z) -> arnold_value(x,z,3)
    D6_Integrand_G           = (x,z) -> arnold_sixth_x(x,z,1)
    D6_IntegrandPrime_G      = (x,z) -> arnold_sixth_x(x,z,2)
    D6_IntegrandPrimePrime_G = (x,z) -> arnold_sixth_x(x,z,3)

    Integrand_K              = (x,z) -> arnold_value(x,z,4)
    Integrand_DK             = (x,z) -> arnold_value(x,z,5)
    Integrand_DDK            = (x,z) -> arnold_value(x,z,6)
    D6_Integrand_K           = (x,z) -> arnold_sixth_x(x,z,4)
    D6_Integrand_DK          = (x,z) -> arnold_sixth_x(x,z,5)
    D6_Integrand_DDK         = (x,z) -> arnold_sixth_x(x,z,6)

    return (Integrand_G, IntegrandPrime_G, IntegrandPrimePrime_G,
            D6_Integrand_G, D6_IntegrandPrime_G, D6_IntegrandPrimePrime_G,
            Integrand_K, Integrand_DK, Integrand_DDK,
            D6_Integrand_K, D6_Integrand_DK, D6_Integrand_DDK)
end

function arnold_value(x,z,which)
    # Compact exact formulas for the integrands. Operations are elementwise.
    R = real_type(eltype(z))
    oneI, two, three, four = (point(R,k) for k in 1:4)
    threeHalves = point(R,3//2)

    x2 = x .^ 2
    x4 = x2 .^ 2
    z2 = z .^ 2
    A = two .* x .- x2
    Q = oneI .+ z .* A .+ (z2 .* x4) ./ four
    Qz = A .+ (z .* x4) ./ two
    Qzz = x4 ./ two

    # Principal square root and the common denominator Q^(3/2).
    sqrtQ = sqrt.(Q)
    D3 = Q .* sqrtQ

    if which == 1      # G integrand
        return oneI ./ sqrtQ
    elseif which == 2  # d/dz of G integrand
        return .-Qz ./ (two .* D3)
    elseif which == 3  # d^2/dz^2 of G integrand
        return (three .* Qz .^ 2 .- two .* Qzz .* Q) ./ (four .* Q .* D3)
    elseif which == 4  # K integrand
        P = oneI .- (z2 .* x4) ./ four
        return P ./ D3
    elseif which == 5  # d/dz of K integrand
        P = oneI .- (z2 .* x4) ./ four
        Pz = .-(z .* x4) ./ two
        return (Pz .* Q .- threeHalves .* P .* Qz) ./ (Q .* D3)
    elseif which == 6  # d^2/dz^2 of K integrand
        P = oneI .- (z2 .* x4) ./ four
        Pz = .-(z .* x4) ./ two
        Pzz = .-x4 ./ two
        numer = Pzz .* Q .^ 2 .- three .* Pz .* Q .* Qz .-
                threeHalves .* P .* Q .* Qzz .+ point(R,15//4) .* P .* Qz .^ 2
        return numer ./ (Q .^ 2 .* D3)
    end
    error("Unknown Arnold integrand index.")
end

function arnold_sixth_x(x,z,which)
    # Exact Taylor coefficients in ascending powers of t.
    # Q(x+t,z) = sum q_k*t^k, P(x+t,z) = sum p_k*t^k.
    # If Q(x+t,z)^(-s) = sum u_n*t^n, then
    #   u_0 = Q(x,z)^(-s)
    #   u_n = -sum_{k=1}^{min(4,n)} (n+(s-1)*k)*q_k*u_{n-k}/(n*q_0).
    # The derivative is 6!*sum_{k=0}^6 p_k*u_{6-k}.
    R = real_type(eltype(z))
    zeroI, oneI, two, three, four = (point(R,k) for k in 0:4)
    half = point(R,1//2)
    threeHalves = point(R,3//2)

    x2 = x .^ 2
    x3 = x2 .* x
    x4 = x2 .^ 2
    z2 = z .^ 2

    # Tuple index k+1 corresponds to degree k.
    q = (oneI .+ z .* (two .* x .- x2) .+ (z2 .* x4) ./ four,
         z .* (two .- two .* x) .+ z2 .* x3,
         .-z .+ threeHalves .* z2 .* x2,
         z2 .* x,
         z2 ./ four)

    # Q_z(x+t,z)
    qz = ((two .* x .- x2) .+ (z .* x4) ./ two,
          (two .- two .* x) .+ two .* z .* x3,
          -oneI .+ three .* z .* x2,
          two .* z .* x,
          z ./ two)

    # Q_zz(x+t,z)
    qzz = (x4 ./ two, two .* x3, three .* x2, two .* x, half)

    if which == 1
        # G: Q^(-1/2).
        s = 1//2
        p = (oneI,)
    elseif which == 2
        # G_z: (-Q_z/2)*Q^(-3/2).
        s = 3//2
        p = poly_scale(qz,-half)
    elseif which == 3
        # G_zz: (3*Q_z^2/4 - Q_zz*Q/2)*Q^(-5/2).
        s = 5//2
        p = poly_lincomb2(poly_conv6(qz,qz,zeroI),point(R,3//4),
                          poly_conv6(qzz,q,zeroI),-half,zeroI)
    elseif which == 4
        # K: P*Q^(-3/2), P=1-z^2*x^4/4.
        s = 3//2
        p = (oneI .- (z2 .* x4) ./ four,
             .-z2 .* x3,
             -threeHalves .* z2 .* x2,
             .-z2 .* x,
             .-z2 ./ four)
    elseif which == 5 || which == 6
        # P and its first two z-derivatives, as Taylor polynomials in x.
        P = (oneI .- (z2 .* x4) ./ four,
             .-z2 .* x3,
             -threeHalves .* z2 .* x2,
             .-z2 .* x,
             .-z2 ./ four)
        Pz = (.-(z .* x4) ./ two,
              -two .* z .* x3,
              -three .* z .* x2,
              -two .* z .* x,
              .-z ./ two)

        if which == 5
            # K_z: (P_z*Q - 3*P*Q_z/2)*Q^(-5/2).
            s = 5//2
            p = poly_lincomb2(poly_conv6(Pz,q,zeroI),oneI,
                              poly_conv6(P,qz,zeroI),-threeHalves,zeroI)
        else
            # K_zz: N*Q^(-7/2), N = P_zz*Q^2 - 3*P_z*Q*Q_z
            #                          - (3/2)*P*Q*Q_zz + (15/4)*P*Q_z^2.
            s = 7//2
            Pzz = (.-x4 ./ two, -two .* x3, -three .* x2, -two .* x, -half)
            qq = poly_conv6(q,q,zeroI)
            qqz = poly_conv6(q,qz,zeroI)
            qqzz = poly_conv6(q,qzz,zeroI)
            qzqz = poly_conv6(qz,qz,zeroI)
            t1 = poly_conv6(Pzz,qq,zeroI)
            t2 = poly_conv6(Pz,qqz,zeroI)
            t3 = poly_conv6(P,qqzz,zeroI)
            t4 = poly_conv6(P,qzqz,zeroI)
            p = [t1[j] .- three .* t2[j] .- threeHalves .* t3[j] .+
                 point(R,15//4) .* t4[j] for j in 1:7]
        end
    else
        error("Unknown sixth-derivative index.")
    end

    # On the certified principal branch, Q^s = Q^floor(s)*sqrt(Q).
    u0 = oneI ./ (integer_power.(q[1],floor(Int,s)) .* sqrt.(q[1]))
    u = Vector{typeof(u0)}(undef,7)
    u[1] = u0
    for n in 1:6
        sumTerms = zeroI
        for k in 1:min(4,n)
            sumTerms = sumTerms .+ point(R,n+(s-1)*k) .* q[k+1] .* u[n-k+1]
        end
        u[n+1] = .-sumTerms ./ (point(R,n) .* q[1])
    end

    # Extract the sixth derivative. Omitted numerator coefficients are zero.
    coefficient = zeroI
    for k in 0:min(6,length(p)-1)
        coefficient = coefficient .+ p[k+1] .* u[7-k]
    end
    return point(R,720) .* coefficient
end

function poly_conv6(a,b,zeroI)
    # Product of Taylor polynomials, truncated after the t^6 coefficient.
    na = length(a)-1
    nb = length(b)-1
    c = Vector{Any}(undef,7)
    for n in 0:6
        tmp = zeroI
        for k in max(0,n-nb):min(n,na)
            tmp = tmp .+ a[k+1] .* b[n-k+1]
        end
        c[n+1] = tmp
    end
    return c
end

function poly_scale(a,scale)
    # Multiply each Taylor coefficient by a scalar.
    return map(ak -> scale .* ak,a)
end

function poly_lincomb2(a,scaleA,b,scaleB,zeroI)
    # Linear combination of Taylor polynomials through degree 6.
    c = Vector{Any}(undef,7)
    for k in 1:7
        ak = k <= length(a) ? a[k] : zeroI
        bk = k <= length(b) ? b[k] : zeroI
        c[k] = scaleA .* ak .+ scaleB .* bk
    end
    return c
end
