import ClimaAnalysis
import CairoMakie
import Makie
import ClimaCoupler: SimOutput

const MAP_WIDTH = 600

"""
    get_pair(model_eval, short_name, season; kwargs...)

Return a pair of simulation and observation `OutputVar`s if it exists or an error if it does
not exist.
"""
function get_pair(model_eval, short_name, season; kwargs...)
    pair = SimOutput.paired_vars(model_eval, short_name, season; kwargs...)
    isnothing(pair) && error("No $season data to compare for $short_name")
    return pair
end

"""
    has_pair(model_eval, short_name, season; kwargs...)

Return whether a pair of simulation and observation `OutputVar`s exists for `model_eval`.
"""
function has_pair(model_eval, short_name, season; kwargs...)
    !isnothing(SimOutput.paired_vars(model_eval, short_name, season; kwargs...))
end

"""
    variable_name(var)

Return the long name of `var` up to its first comma, in lowercase apart from acronyms such
as TOA. For example, `"TOA Outgoing Shortwave Radiation, average within 1 Month"` becomes
`"TOA outgoing shortwave radiation"`.
"""
function variable_name(var)
    words = split(first(split(ClimaAnalysis.long_name(var), ",")))
    return join((word == uppercase(word) ? word : lowercase(word) for word in words), " ")
end

"""
    unit_label(units)

Return `units` as Makie rich text, with exponents such as the `-2` in `"W m^-2"` as
superscripts.
"""
function unit_label(units)
    parts = Any[]
    position = 1
    for m in eachmatch(r"\^(-?\d+)", units)
        push!(parts, units[position:(m.offset - 1)])
        push!(parts, CairoMakie.superscript(replace(m[1], "-" => "−")))
        position = m.offset + length(m.match)
    end
    return CairoMakie.rich(parts..., units[position:end])
end
