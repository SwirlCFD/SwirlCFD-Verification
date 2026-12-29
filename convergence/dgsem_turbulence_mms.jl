using SwirlCFD

# The DGSEM with the turbulence models (dgsem/turbulence.jl, komega.jl and kepsilon.jl): the order of
# accuracy in space against manufactured_turbulence, as MAC2's in komega_sa_mms.jl and
# kepsilon_mms.jl. The runs go from the exact state to t = 0.5 with RK3CN at its default step, on K × K
# elements of degree 2, 3 and 4. The argument names the models: sa (the default), komega or kepsilon,
# the last with the k-ε models without wall functions.
const SCFD = SwirlCFD
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

const MODELS = Dict("sa" => ("Spalart–Allmaras" => SpalartAllmaras(),),
                    "komega" => ("k-ω" => KOmega(), "SST" => KOmegaSST()),
                    "kepsilon" => ("the standard k-ε model" => KEpsilon(wall_functions = false),
                                   "Launder & Sharma's" => LaunderSharmaKEpsilon(), "Chien's" => ChienKEpsilon()))

function dgsem_turbulence_mms(models; ps = (2, 3, 4), Ks = (4, 8, 16))
    for (name, model) in models, p in ps
        pb = manufactured_turbulence(; model)
        println("\nDGSEM(K, $p), the manufactured solution for $name (RK3-CN at its default step, t = 0.5), K = $Ks")
        r = mms_convergence(K -> DGSEM(K, p), Ks; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        foreach(f -> show_orders(string(f), r.et[f], r.order_t[f]), SCFD.field_names(SCFD.viscosity_model(pb)))
        flush(stdout)
    end
end

dgsem_turbulence_mms(MODELS[isempty(ARGS) ? "sa" : ARGS[1]])
