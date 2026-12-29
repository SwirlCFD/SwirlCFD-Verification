using SwirlCFD

# The DGSEM with Spalart–Allmaras (dgsem/turbulence.jl): the order of accuracy in space against
# manufactured_turbulence, as MAC2's in komega_sa_mms.jl. The runs go from the exact state to t = 0.5
# with RK3CN at its default step, on K × K elements of degree 2, 3 and 4.
const SCFD = SwirlCFD
show_orders(name, e, o) = println(rpad(name, 12), " error ", round.(e, sigdigits = 4), "  order ", round.(o, digits = 2))

function dgsem_turbulence_mms(; ps = (2, 3, 4), Ks = (4, 8, 16))
    for (name, model) in (("Spalart–Allmaras", SpalartAllmaras()),), p in ps
        pb = manufactured_turbulence(; model)
        println("\nDGSEM(K, $p), the manufactured solution for $name (RK3-CN at its default step, t = 0.5), K = $Ks")
        r = mms_convergence(K -> DGSEM(K, p), Ks; pb, tend = 0.5)
        show_orders("velocity", r.eu, r.order_u)
        show_orders("pressure", r.ep, r.order_p)
        foreach(f -> show_orders(string(f), r.et[f], r.order_t[f]), SCFD.field_names(SCFD.viscosity_model(pb)))
        flush(stdout)
    end
end

dgsem_turbulence_mms()
