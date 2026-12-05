# Thin access to the native interval types and their audited operations.
import IntervalArithmetic as IA
import Arblib

const IAReal{T} = IA.Interval{T}
const IAComplex{T} = Complex{IAReal{T}}
const Arb = Arblib.Arb
const Acb = Arblib.Acb

real_type(::Type{T}) where {T<:Real} = T
real_type(::Type{Complex{T}}) where {T<:Real} = T
real_type(::Type{Acb}) = Arb

point(::Type{T}, x) where {T<:AbstractFloat} = T(x)
point(::Type{IAReal{T}}, x) where {T} = IA.interval(T,x)
point(::Type{IAReal{T}}, x::AbstractString) where {T} = parse(IAReal{T},x)
point(::Type{Arb}, x) = Arb(x)

endpoint_interval(::Type{IAReal{T}}, lo, hi) where {T} = IA.interval(T,lo,hi)
endpoint_interval(::Type{Arb}, lo, hi) = Arb((lo,hi))

rectangle(x::IAReal, y::IAReal) = complex(x,y)
rectangle(x::Arb, y::Arb) = Acb(x,y)
function unit_disk_rectangle(R)
    side = checked(endpoint_interval(R,-1,1))
    return checked(rectangle(side,side))
end

# Proof-relevant IEEE decorations must guarantee continuous evaluation.
# Keep the distinction between a nonfinite candidate remainder and an
# invalid result in a proof step. In particular, an NG value is an error.
function candidate_isfinite(x::IAReal)
    IA.isguaranteed(x) || error("IntervalArithmetic produced an NG interval: $x")
    (IA.isnai(x) || IA.isempty_interval(x)) &&
        error("IntervalArithmetic produced a NaI or empty interval: $x")
    IA.isbounded(x) || return false
    IA.decoration(x) >= IA.dac ||
        error("IntervalArithmetic produced a decoration weaker than dac: $x")
    return true
end
candidate_isfinite(x::IAComplex) =
    candidate_isfinite(real(x)) & candidate_isfinite(imag(x))
candidate_isfinite(x::Union{Arb,Acb}) = isfinite(x)

function checked(x)
    candidate_isfinite(x) || error("Nonfinite enclosure in a proof step: $x")
    return x
end

lower(x::IAReal) = IA.inf(checked(x))
upper(x::IAReal) = IA.sup(checked(x))
lower(x::Arb) = BigFloat(Arblib.lbound(checked(x)),RoundDown)
upper(x::Arb) = BigFloat(Arblib.ubound(checked(x)),RoundUp)

modulus_lower(x::Union{IAReal,IAComplex}) = lower(abs(checked(x)))
modulus_upper(x::Union{IAReal,IAComplex}) = upper(abs(checked(x)))
modulus_lower(x::Union{Arb,Acb}) = BigFloat(Arblib.abs_lbound(checked(x)),RoundDown)
modulus_upper(x::Union{Arb,Acb}) = BigFloat(Arblib.abs_ubound(checked(x)),RoundUp)

function branch_safe(q)
    checked(q)
    return lower(real(q)) > 0 || lower(imag(q)) > 0 || upper(imag(q)) < 0
end

# Use the native small-integer power dispatch, also when n comes from s.
integer_power(x,n) = Base.literal_pow(^,x,Val(n))

function with_backend(f, backend, bits)
    if backend == :IntervalArithmetic && bits == 53
        # Use the rounding library’s documented MPFR fallback for binary64.
        # Preserve directed elementary arithmetic with IA’s :correct mode.
        IA.CRlibm.setup(true)
        IA.configure(; numtype=Float64, rounding=:correct)
        return Base.invokelatest(f,IAReal{Float64})
    elseif backend == :IntervalArithmetic && bits >= 64
        IA.configure(; numtype=BigFloat, rounding=:correct)
        return setprecision(BigFloat,bits) do
            Base.invokelatest(f,IAReal{BigFloat})
        end
    elseif backend == :Arb && bits >= 64
        # Keep the scoped MPFR precision equal to the Arb working precision
        # for endpoint meshes and the decimal report.
        return setprecision(BigFloat,bits) do
            setprecision(Arb,bits) do
                f(Arb)
            end
        end
    end
    throw(ArgumentError("Choose IA at 53 bits or either backend at 64 or more bits."))
end
