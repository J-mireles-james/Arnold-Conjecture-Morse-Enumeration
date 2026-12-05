# Presentation only: no proof decisions use this output.
# AI-assisted reporting utility, distributed under the project MIT license.

# Exact decimal parser for the outward-rounded certificate endpoints.
function report_decimal_rational(s)
    m = match(r"^([+-]?)(\d+)\.(\d+)[eE]([+-]?\d+)$",strip(s))
    m === nothing && error("Unexpected decimal format: $s")
    sign = m[1] == "-" ? -1 : 1
    numerator = sign*parse(BigInt,m[2]*m[3])
    exponent = parse(Int,m[4])-length(m[3])
    return exponent >= 0 ? (numerator*big(10)^exponent)//big(1) :
                          numerator//(big(10)^(-exponent))
end

function report_width(value)
    endpoints = split(value[2:end-1],", ")
    width = report_decimal_rational(endpoints[2])-report_decimal_rational(endpoints[1])
    # Approximate display only; the underlying printed endpoints remain rigorous.
    return @sprintf("%.6e",BigFloat(width))
end

function report_comparison(summaries; directory=nothing)
    columns = [Dict(rows) for (_,rows) in summaries]
    labels = unique([label for (_,rows) in summaries for (label,_) in rows if label != "Proof status"])
    push!(labels,"Proof status")
    headings = ["Certified quantity"; [name for (name,_) in summaries]]
    table = Vector{String}[headings]
    for label in labels
        vals = [get(col,label,"--") for col in columns]
        push!(table,[label; vals])
        if any(v -> startswith(v,"["),vals)
            push!(table,[label*" width (approx.)"; [startswith(v,"[") ? report_width(v) : "--" for v in vals]])
        end
    end
    println("\n===== PROOF RESULTS COMPARISON =====")
    println("Bounds are outward-rounded; widths and times are approximate.")
    println(join(headings," | "))
    for row in table[2:end]
        println(join(row," | "))
    end
    println("===== END PROOF RESULTS COMPARISON =====")
    if directory !== nothing
        path = joinpath(directory,"comparison.tsv")
        open(path,"w") do io
            for row in table
                println(io,join(row,'\t'))
            end
        end
        println("Comparison table: $path")
    end
    return nothing
end
