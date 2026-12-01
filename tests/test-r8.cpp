#include <doctest/doctest.h>
    using doctest::Approx;
#include <calculisto/iapws/r8.hpp>
#include <calculisto/iapws/r6_inverse.hpp>
    using namespace calculisto::thermodynamics::iapws;
    using namespace calculisto::thermodynamics::iapws::r8;
#include <calculisto/finite_difference/finite_difference.hpp>
    using calculisto::finite_difference::central_finite_difference;

TEST_CASE("r8.hpp")
{
SUBCASE ("details")
{
        using calculisto::thermodynamics::iapws::r6_inverse::density_pt;
    CHECK (density_pt (   0.101325e6, 240.) == Approx { 54.33701e3 * molar_mass });
    CHECK (density_pt (   0.101325e6, 300.) == Approx { 55.31735e3 * molar_mass });
    CHECK (density_pt (  10e6       , 300.) == Approx { 55.56148e3 * molar_mass });
    CHECK (density_pt (1000e6       , 300.) == Approx { 68.69265e3 * molar_mass });
    CHECK (density_pt (  10e6       , 650.) == Approx {  2.24692e3 * molar_mass });
    CHECK (density_pt ( 100e6       , 650.) == Approx { 40.31090e3 * molar_mass });
    CHECK (density_pt ( 500e6       , 650.) == Approx { 52.58636e3 * molar_mass });
    CHECK (density_pt (  10e6       , 870.) == Approx {  1.45275e3 * molar_mass });
    CHECK (density_pt ( 100e6       , 870.) == Approx { 20.98927e3 * molar_mass });
    CHECK (density_pt ( 500e6       , 870.) == Approx { 45.01376e3 * molar_mass });
}
SUBCASE ("main API")
{
        using calculisto::thermodynamics::iapws::r6_inverse::density_pt;
    CHECK (relative_permittivity_dt (density_pt (   0.101325e6, 240.), 240.) == Approx { 104.34982 }.scale (1e2).epsilon (1e-7));
    CHECK (relative_permittivity_dt (density_pt (   0.101325e6, 300.), 300.) == Approx {  77.74735 }.scale (1e1).epsilon (1e-7));
    CHECK (relative_permittivity_dt (density_pt (  10e6       , 300.), 300.) == Approx {  78.11269 }.scale (1e1).epsilon (1e-7));
    CHECK (relative_permittivity_dt (density_pt (1000e6       , 300.), 300.) == Approx { 103.69632 }.scale (1e2).epsilon (1e-7));
    CHECK (relative_permittivity_dt (density_pt (  10e6       , 650.), 650.) == Approx {   1.26715 }.scale (1e0).epsilon (1e-5));
    CHECK (relative_permittivity_dt (density_pt ( 100e6       , 650.), 650.) == Approx {  17.71733 }.scale (1e1).epsilon (1e-6));
    CHECK (relative_permittivity_dt (density_pt ( 500e6       , 650.), 650.) == Approx {  26.62132 }.scale (1e1).epsilon (1e-7));
    CHECK (relative_permittivity_dt (density_pt (  10e6       , 870.), 870.) == Approx {   1.12721 }.scale (1e0).epsilon (1e-6));
    CHECK (relative_permittivity_dt (density_pt ( 100e6       , 870.), 870.) == Approx {   4.98281 }.scale (1e0).epsilon (1e-6));
    CHECK (relative_permittivity_dt (density_pt ( 500e6       , 870.), 870.) == Approx {  15.09746 }.scale (1e1).epsilon (1e-7));
} // SUBCASE ("main API")
    //
SUBCASE ("Derivatives")
{
    // https://doi.org/10.1063/1.555997
    // Fernandez et al. 1997, table 12
        struct
    data_t
    {
            double
          T 
        , P
        , rho_m
        , epsilon
        , dedp
        , dedt
        , dedpp
        , dedtt
        , dedpt
        ;
    };
        constexpr auto
    data = std::array <data_t, 41> //{{{
    {{
          { 270     , 0.101325e6 , 55.4827e3 , 89.1821 , 0.0426805e-6  , -0.409375  , -0.56745e4 , 0.22655e-2 , -0.28474e3 }
        , { 300     , 0.101325e6 , 55.3174e3 , 77.7474 , 0.0371860e-6  , -0.355908  , -0.57134e4 , 0.15732e-2 , -0.11007e3 }
        , { 300     , 10.0e6     , 55.5615e3 , 78.1127 , 0.0366343e-6  , -0.357011  , -0.54389e4 , 0.16084e-2 , -0.11278e3 }
        , { 300     , 100.0e6    , 57.5729e3 , 81.2159 , 0.0325748e-6  , -0.367852  , -0.37492e4 , 0.19041e-2 , -0.12492e3 }
        , { 300     , 1000.0e6   , 68.6927e3 , 103.696 , 0.0212872e-6  , -0.481815  , -0.50341e5 , 0.35760e-2 , -0.12120e3 }
        , { 350     , 0.101325e6 , 54.0502e3 , 61.7889 , 0.0348273e-6  , -0.284834  , -0.77769e4 , 0.12805e-2 , -0.24820e5 }
        , { 350     , 10.0e6     , 54.2922e3 , 62.1299 , 0.0340834e-6  , -0.284884  , -0.72639e4 , 0.12933e-2 , -0.75556e5 }
        , { 350     , 100.0e6    , 56.2620e3 , 64.9510 , 0.0290383e-6  , -0.286956  , -0.43440e4 , 0.13909e-2 , -0.33972e4 }
        , { 350     , 1000.0e6   , 67.2951e3 , 83.6084 , 0.0168932e-6  , -0.334865  , -0.44415e5 , 0.21576e-2 , -0.57491e4 }
        , { 400     , 10.0e6     , 52.3122e3 , 49.3850 , 0.0350839e-6  , -0.227249  , -0.10647e3 , 0.10124e-2 ,  0.46103e4 }
        , { 400     , 100.0e6    , 54.4995e3 , 52.2009 , 0.0282478e-6  , -0.225663  , -0.54619e4 , 0.10752e-2 , -0.15232e5 }
        , { 400     , 1000.0e6   , 65.9422e3 , 69.1249 , 0.0147872e-6  , -0.251380  , -0.42334e5 , 0.13147e-2 , -0.32072e4 }
        , { 450     , 10.0e6     , 49.7447e3 , 39.1716 , 0.0389336e-6  , -0.183607  , -0.17795e3 , 0.73430e-3 ,  0.11397e3 }
        , { 450     , 100.0e6    , 52.3729e3 , 42.1495 , 0.0287410e-6  , -0.178549  , -0.73129e4 , 0.81662e-3 ,  0.21191e4 }
        , { 450     , 1000.0e6   , 64.5983e3 , 58.0200 , 0.0134011e-6  , -0.195865  , -0.40222e5 , 0.94387e-3 , -0.24640e4 }
        , { 500     , 10.0e6     , 46.5175e3 , 30.7941 , 0.0476630e-6  , -0.153818  , -0.36298e3 , 0.45362e-3 ,  0.25663e3 }
        , { 500     , 100.0e6    , 49.9140e3 , 34.1490 , 0.0304254e-6  , -0.143247  , -0.10411e3 , 0.60342e-3 ,  0.47211e4 }
        , { 500     , 1000.0e6   , 63.2530e3 , 49.3017 , 0.0122648e-6  , -0.154787  , -0.39098e5 , 0.71269e-3 , -0.21035e4 }
        , { 550     , 10.0e6     , 42.2875e3 , 23.5308 , 0.0695410e-6  , -0.139993  , -0.10916e2 , 0.48765e-4 ,  0.73366e3 }
        , { 550     , 100.0e6    , 47.1146e3 , 27.6672 , 0.0335966e-6  , -0.117403  , -0.15734e3 , 0.43823e-3 ,  0.81280e4 }
        , { 550     , 1000.0e6   , 61.9090e3 , 42.3775 , 0.0112878e-6  , -0.123594  , -0.39018e5 , 0.54304e-3 , -0.18089e4 }
        , { 600     , 100.0e6    , 43.9346e3 , 22.2903 , 0.0387450e-6  , -0.0986724 , -0.25140e3 , 0.31810e-3 ,  0.12680e3 }
        , { 600     , 1000.0e6   , 60.5715e3 , 36.8195 , 0.0104519e-6  , -0.0997915 , -0.39700e5 , 0.41510e-3 , -0.15389e4 }
        , { 650     , 100.0e6    , 40.3109e3 , 17.7173 , 0.0464881e-6  , -0.0848987 , -0.41946e3 , 0.23996e-3 ,  0.18454e3 }
        , { 650     , 1000.0e6   , 59.2461e3 , 32.3058 , 0.00974377e-6 , -0.0815521 , -0.40842e5 , 0.31914e-3 , -0.12995e4 }
        , { 700     , 100.0e6    , 36.1790e3 , 13.7544 , 0.0571346e-6  , -0.0738557 , -0.69943e3 , 0.21178e-3 ,  0.23622e3 }
        , { 700     , 1000.0e6   , 57.9372e3 , 28.5951 , 0.00914626e-6 , -0.0674716 , -0.42191e5 , 0.24759e-3 , -0.10969e4 }
        , { 750     , 100.0e6    , 31.5575e3 , 10.3360 , 0.0686834e-6  , -0.0625236 , -0.10220e2 , 0.25447e-3 ,  0.19846e3 }
        , { 750     , 1000.0e6   , 56.6489e3 , 25.5072 , 0.00864069e-6 , -0.0564897 , -0.43557e5 , 0.19428e-3 , -0.93141e5 }
        , { 800     , 100.0e6    , 26.7676e3 , 7.56225 , 0.0734450e-6  , -0.0478270 , -0.98076e3 , 0.32280e-3 , -0.30196e4 }
        , { 800     , 1000.0e6   , 55.3842e3 , 22.9077 , 0.00820919e-6 , -0.0478210 , -0.44801e5 , 0.15437e-3 , -0.79981e5 }
        , { 273.150 , 0.101325e6 , 55.4998e3 , 87.9035 , 0.0418297e-6  , -0.402570  , -0.55072e4 , 0.20674e-2 , -0.25617e3 }
        , { 273.150 , 100.0e6    , 58.0218e3 , 91.8380 , 0.0371765e-6  , -0.426331  , -0.40152e4 , 0.26183e-2 , -0.21982e3 }
        , { 298.144 , 0.101325e6 , 55.3447e3 , 78.4106 , 0.0373966e-6  , -0.358840  , -0.56606e4 , 0.15870e-2 , -0.11689e3 }
        , { 298.144 , 50.0e6     , 56.5321e3 , 80.2114 , 0.0348736e-6  , -0.364953  , -0.45377e4 , 0.17668e-2 , -0.12688e3 }
        , { 298.144 , 200.0e6    , 59.5001e3 , 85.0175 , 0.0296950e-6  , -0.384517  , -0.25672e4 , 0.22195e-2 , -0.13070e3 }
        , { 373.124 , 0.101325e6 , 53.1975e3 , 55.5333 , 0.0350994e-6  , -0.256700  , -0.92518e4 , 0.11525e-2 ,  0.25266e4 }
        , { 373.124 , 100.0e6    , 55.4962e3 , 58.6727 , 0.0284747e-6  , -0.256655  , -0.47909e4 , 0.12341e-2 , -0.16042e4 }
        , { 473.110 , 100.0e6    , 51.2774e3 , 38.2317 , 0.0293588e-6  , -0.160903  , -0.85449e4 , 0.71214e-3 ,  0.32458e4 }
        , { 673.102 , 100.0e6    , 38.4676e3 , 15.8180 , 0.0510736e-6  , -0.0796130 , -0.53399e3 , 0.21952e-3 ,  0.21205e3 }
        , { 773.071 , 100.0e6    , 29.3314e3 , 8.96472 , 0.0723386e-6  , -0.0562017 , -0.10733e2 , 0.29368e-3 ,  0.11028e3 }
    }}; //}}}
    for (auto const& e: data)
    {
            const auto
        temperature = e.T;
            const auto
        pressure = e.P;
            const auto
        density = r6_inverse::density_pt (pressure, temperature);
        INFO("T= ", temperature, ", P= ", pressure, ", D= ", density);
        {
                const auto
            molar_density = density / molar_mass;

                const auto
            dgdt = r8::detail::dgdt (molar_density, temperature);
            CHECK(dgdt == Approx { 
                central_finite_difference <1> (
                      r8::detail::g <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dgdtt = r8::detail::dgdtt (molar_density, temperature);
            CHECK(dgdtt == Approx { 
                central_finite_difference <1> (
                      r8::detail::dgdt <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dgdr = r8::detail::dgdr (molar_density, temperature);
            CHECK(dgdr == Approx { 
                central_finite_difference <0> (
                      r8::detail::g <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dgdrr = r8::detail::dgdrr (molar_density, temperature);
            CHECK(dgdrr == Approx { 
                central_finite_difference <0> (
                      r8::detail::dgdr <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dgdtr = r8::detail::dgdtr (molar_density, temperature);
            CHECK(dgdtr == Approx { 
                central_finite_difference <0> (
                    r8::detail::dgdt <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
            
                const auto
            g = r8::detail::g (molar_density, temperature);

                const auto
            dadt = r8::detail::dadt (molar_density, temperature, g, dgdt);
            CHECK(dadt == Approx { 
                central_finite_difference <1> (
                    [=](auto md, auto t)
                    {
                            const auto
                        g_ = r8::detail::g (md, t);
                        return r8::detail::a (md, t, g_);
                    }
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dadtt = r8::detail::dadtt (molar_density, temperature, g, dgdt, dgdtt);
            CHECK(dadtt == Approx { 
                central_finite_difference <1> (
                    [=](auto md, auto t)
                    {
                            const auto
                        g_ = r8::detail::g (md, t);
                            const auto
                        dgdt_ = r8::detail::dgdt (md, t);
                        return r8::detail::dadt (md, t, g_, dgdt_);
                    }
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dadr = r8::detail::dadr (molar_density, temperature, g, dgdr);
            CHECK(dadr == Approx { 
                central_finite_difference <0> (
                    [=](auto md, auto t)
                    {
                            const auto
                        g_ = r8::detail::g (md, t);
                        return r8::detail::a (md, t, g_);
                    }
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dadrr = r8::detail::dadrr (molar_density, temperature, dgdr, dgdrr);
            CHECK(dadrr == Approx { 
                central_finite_difference <0> (
                    [=](auto md, auto t)
                    {
                            const auto
                        g_ = r8::detail::g (md, t);
                            const auto
                        dgdr_ = r8::detail::dgdr (md, t);
                        return r8::detail::dadr (md, t, g_, dgdr_);
                    }
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dadtr = r8::detail::dadtr (molar_density, temperature, g, dgdt, dgdr, dgdtr);
            CHECK(dadtr == Approx { 
                central_finite_difference <0> (
                    [=](auto md, auto t)
                    {
                            const auto
                        g_ = r8::detail::g (md, t);
                            const auto
                        dgdt_ = r8::detail::dgdt (md, t);
                        return r8::detail::dadt (md, t, g_, dgdt_);
                    }
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });

                const auto
            A = r8::detail::a (molar_density, temperature, g);
                const auto
            B = r8::detail::b (molar_density);
                const auto
            half_dcdt = r8::detail::half_dcdt (A, B, dadt);
            CHECK(half_dcdt == Approx { 0.5 * central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                    return r8::detail::c (A_, B);
                }
                , 1e-6
                , temperature
            )});
                const auto
            half_dcdtt = r8::detail::half_dcdtt (A, B, dadt, dadtt);
            CHECK(half_dcdtt == Approx { central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    dgdt_ = r8::detail::dgdt (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                        const auto
                    dadt_ = r8::detail::dadt (molar_density, T, g_, dgdt_);
                    return r8::detail::half_dcdt (A_, B, dadt_);
                }
                , 1e-6
                , temperature
            )});
                const auto
            dbdr = r8::detail::dbdr ();
                const auto
            half_dcdr = r8::detail::half_dcdr (A, B, dadr, dbdr);
            CHECK(half_dcdr == Approx { 0.5 * central_finite_difference (
                [=](auto D)
                {
                        const auto
                    g_ = r8::detail::g (D, temperature);
                        const auto
                    A_ = r8::detail::a (D, temperature, g_);
                        const auto
                    B_ = r8::detail::b (D);
                    return r8::detail::c (A_, B_);
                }
                , 1e-5
                , molar_density
            )});
                const auto
            half_dcdrr = r8::detail::half_dcdrr (A, B, dadr, dadrr, dbdr);
            CHECK(half_dcdrr == Approx { central_finite_difference (
                [=](auto D)
                {
                        const auto
                    g_ = r8::detail::g (D, temperature);
                        const auto
                    dgdr_ = r8::detail::dgdr (D, temperature);
                        const auto
                    A_ = r8::detail::a (D, temperature, g_);
                        const auto
                    B_ = r8::detail::b (D);
                        const auto
                    dadr_ = r8::detail::dadr (D, temperature, g_, dgdr_);
                    return r8::detail::half_dcdr (A_, B_, dadr_, dbdr);
                }
                , 1e-6
                , molar_density
            )});
                const auto
            half_dcdtr = r8::detail::half_dcdtr (A, B, dadt, dadr, dbdr, dadtr);
            CHECK(half_dcdtr == Approx { central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    dgdr_ = r8::detail::dgdr (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                        const auto
                    B_ = r8::detail::b (molar_density);
                        const auto
                    dadr_ = r8::detail::dadr (molar_density, T, g_, dgdr_);
                    return r8::detail::half_dcdr (A_, B_, dadr_, dbdr);
                }
                , 1e-6
                , temperature
            )});

                const auto
            C = r8::detail::c (A, B);
                const auto
            sqrtc = sqrt (C);
                const auto
            dddt = r8::detail::dddt (dadt, half_dcdt, sqrtc);
            CHECK(dddt == Approx { central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                        const auto
                    C_ = r8::detail::c (A_, B);
                    return r8::detail::d (A_, B, sqrt (C_));
                }
                , 1e-6
                , temperature
            )});
                const auto
            dddtt = r8::detail::dddtt (dadtt, half_dcdt, half_dcdtt, C, sqrtc);
            CHECK(dddtt == Approx { central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    dgdt_ = r8::detail::dgdt (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                        const auto
                    C_ = r8::detail::c (A_, B);
                        const auto
                    sqrtc_ = sqrt (C_);
                        const auto
                    dadt_ = r8::detail::dadt (molar_density, T, g_, dgdt_);
                        const auto
                    half_dcdt_ = r8::detail::half_dcdt (A_, B, dadt_);
                    return r8::detail::dddt (dadt_, half_dcdt_, sqrtc_);
                }
                , 1e-6
                , temperature
            )});
                const auto
            dddr = r8::detail::dddr (dadr, dbdr, half_dcdr, sqrtc);
            CHECK(dddr == Approx { central_finite_difference (
                [=](auto D)
                {
                        const auto
                    g_ = r8::detail::g (D, temperature);
                        const auto
                    A_ = r8::detail::a (D, temperature, g_);
                        const auto
                    B_ = r8::detail::b (D);
                        const auto
                    C_ = r8::detail::c (A_, B_);
                    return r8::detail::d (A_, B_, sqrt (C_));
                }
                , 1e-6
                , molar_density
            )});
                const auto
            dddrr = r8::detail::dddrr (dadrr, half_dcdr, half_dcdrr, C, sqrtc);
            CHECK(dddrr == Approx { central_finite_difference (
                [=](auto D)
                {
                        const auto
                    g_ = r8::detail::g (D, temperature);
                        const auto
                    dgdr_ = r8::detail::dgdr (D, temperature);
                        const auto
                    A_ = r8::detail::a (D, temperature, g_);
                        const auto
                    B_ = r8::detail::b (D);
                        const auto
                    C_ = r8::detail::c (A_, B_);
                        const auto
                    sqrtc_ = sqrt (C_);
                        const auto
                    dadr_ = r8::detail::dadr (D, temperature, g_, dgdr_);
                        const auto
                    half_dcdr_ = r8::detail::half_dcdr (A_, B_, dadr_, dbdr);
                    return r8::detail::dddr (dadr_, dbdr, half_dcdr_, sqrtc_);
                }
                , 1e-6
                , molar_density
            )});
                const auto
            dddtr = r8::detail::dddtr (dadtr, half_dcdt, half_dcdr, half_dcdtr, C, sqrtc);
            CHECK(dddtr == Approx { central_finite_difference (
                [=](auto T)
                {
                        const auto
                    g_ = r8::detail::g (molar_density, T);
                        const auto
                    dgdr_ = r8::detail::dgdr (molar_density, T);
                        const auto
                    A_ = r8::detail::a (molar_density, T, g_);
                        const auto
                    B_ = r8::detail::b (molar_density);
                        const auto
                    dadr_ = r8::detail::dadr (molar_density, T, g_, dgdr_);
                        const auto
                    C_ = r8::detail::c (A_, B_);
                        const auto
                    sqrtc_ = sqrt (C_);
                        const auto
                    half_dcdr_ = r8::detail::half_dcdr (A_, B_, dadr_, dbdr);
                    return r8::detail::dddr (dadr_, dbdr, half_dcdr_, sqrtc_);
                }
                , 1e-6
                , temperature
            )});


                const auto
            dedt = r8::detail::dedt (molar_density, temperature);
            CHECK(dedt == Approx { 
                central_finite_difference <1> (
                      r8::detail::e <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dedtt = r8::detail::dedtt (molar_density, temperature);
            CHECK(dedtt == Approx { 
                central_finite_difference <1> (
                      r8::detail::dedt <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dedr = r8::detail::dedr (molar_density, temperature);
            CHECK(dedr == Approx { 
                central_finite_difference <0> (
                      r8::detail::e <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dedrr = r8::detail::dedrr (molar_density, temperature);
            CHECK(dedrr == Approx { 
                central_finite_difference <0> (
                      r8::detail::dedr <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
                const auto
            dedtr = r8::detail::dedtr (molar_density, temperature);
            CHECK(dedtr == Approx { 
                central_finite_difference <0> (
                      r8::detail::dedt <double, double>
                    , 1e-6
                    , molar_density
                    , temperature
                ) 
            });
        }
        {
                const auto
            relative_permittivity = relative_permittivity_dt (density, temperature);
            CHECK(relative_permittivity == Approx { e.epsilon });
        }{
                const auto
            d_relative_permittivity_d_density_at_temperature = d_relative_permittivity_d_density_at_temperature_dt (density, temperature);
                const auto
            d_relative_permittivity_d_density_at_temperature_fd = central_finite_difference <0> (
                relative_permittivity_dt <double, double>
                , 1e-6
                , density
                , temperature
            );
            CHECK(d_relative_permittivity_d_density_at_temperature == Approx { d_relative_permittivity_d_density_at_temperature_fd });
        }{
                const auto
            d_relative_permittivity_d2_density_at_temperature = d_relative_permittivity_d2_density_at_temperature_dt (density, temperature);
                const auto
            d_relative_permittivity_d2_density_at_temperature_fd = central_finite_difference <0> (
                  d_relative_permittivity_d_density_at_temperature_dt <double, double>
                , 1e-6
                , density
                , temperature
            );
            CHECK(d_relative_permittivity_d2_density_at_temperature == Approx { d_relative_permittivity_d2_density_at_temperature_fd });
        }{
                const auto
            d_relative_permittivity_d_temperature_at_density = d_relative_permittivity_d_temperature_at_density_dt (density, temperature);
                const auto
            d_relative_permittivity_d_temperature_at_density_fd = central_finite_difference <1> (
                relative_permittivity_dt <double, double>
                , 1e-6
                , density
                , temperature
            );
            CHECK(d_relative_permittivity_d_temperature_at_density == Approx { d_relative_permittivity_d_temperature_at_density_fd });
        }{
                const auto
            d_relative_permittivity_d2_temperature_at_density = d_relative_permittivity_d2_temperature_at_density_dt (density, temperature);
                const auto
            d_relative_permittivity_d2_temperature_at_density_fd = central_finite_difference <1> (
                d_relative_permittivity_d_temperature_at_density_dt <double, double>
                , 1e-6
                , density
                , temperature
            );
            CHECK(d_relative_permittivity_d2_temperature_at_density == Approx { d_relative_permittivity_d2_temperature_at_density_fd });
        }
            const auto
        d_density_d_pressure = 1 / r6::d_pressure_d_density_at_temperature_dt (density, temperature);
        {
                const auto
            d_relative_permittivity_d_pressure_at_temperature = d_relative_permittivity_d_pressure_at_temperature_dt (density, temperature, d_density_d_pressure);
                const auto
            d_relative_permittivity_d_pressure_at_temperature_fd = central_finite_difference <0> (
                [=](auto p, auto t)
                {
                        const auto
                    d = r6_inverse::density_pt (p, t);
                    return relative_permittivity_dt (d, t);
                }
                , 1e-6
                , pressure
                , temperature
            );
            CHECK(d_relative_permittivity_d_pressure_at_temperature == Approx { d_relative_permittivity_d_pressure_at_temperature_fd });
        }
            const auto
        d_density_d_temperature_at_pressure = r6::d_density_d_temperature_at_pressure_dt (density, temperature);
        {
                const auto
            d_relative_permittivity_d_temperature_at_pressure = d_relative_permittivity_d_temperature_at_pressure_dt (density, temperature, d_density_d_temperature_at_pressure);
                const auto
            d_relative_permittivity_d_temperature_at_pressure_fd = central_finite_difference <1> (
                [=](auto p, auto t)
                {
                        const auto
                    d = r6_inverse::density_pt (p, t);
                    return relative_permittivity_dt (d, t);
                }
                , 1e-6
                , pressure
                , temperature
            );
            CHECK(d_relative_permittivity_d_temperature_at_pressure == Approx { d_relative_permittivity_d_temperature_at_pressure_fd });
        }{
                const auto
            d_density_d_temperature_at_pressure_d_temperature_at_density = r6::d_density_d_temperature_at_pressure_d_temperature_at_density_dt (density, temperature);
                const auto
            d_density_d_temperature_at_pressure_d_density_at_temperature = r6::d_density_d_temperature_at_pressure_d_density_at_temperature_dt (density, temperature);
            {
                CHECK(
                    d_density_d_temperature_at_pressure == Approx { 
                        central_finite_difference <1> (
                            r6_inverse::density_pt <double, double>
                            , 1e-6
                            , pressure
                            , temperature
                        ) 
                });
                CHECK(
                    d_density_d_temperature_at_pressure_d_temperature_at_density == Approx { central_finite_difference <1> (
                          r6::d_density_d_temperature_at_pressure_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
                CHECK(
                    d_density_d_temperature_at_pressure_d_density_at_temperature == Approx { central_finite_difference <0> (
                          r6::d_density_d_temperature_at_pressure_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
                CHECK(
                    d_relative_permittivity_d2_temperature_at_density_dt (density, temperature) == Approx { central_finite_difference <1> (
                          r8::d_relative_permittivity_d_temperature_at_density_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
                CHECK(
                    d_relative_permittivity_d_density_temperature_at_temperature_density_dt (density, temperature) == Approx { central_finite_difference <1> (
                          r8::d_relative_permittivity_d_density_at_temperature_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
                CHECK(
                    d_relative_permittivity_d_density_at_temperature_dt (density, temperature) == Approx { central_finite_difference <0> (
                          r8::relative_permittivity_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
                CHECK(
                    d_relative_permittivity_d2_density_at_temperature_dt (density, temperature) == Approx { central_finite_difference <0> (
                          r8::d_relative_permittivity_d_density_at_temperature_dt <double, double>
                        , 1e-6
                        , density
                        , temperature
                ) });
            }
                const auto
            d_relative_permittivity_d2_temperature_at_pressure = d_relative_permittivity_d2_temperature_at_pressure_dt (
                  density
                , temperature
                , d_density_d_temperature_at_pressure
                , d_density_d_temperature_at_pressure_d_temperature_at_density
                , d_density_d_temperature_at_pressure_d_density_at_temperature
            );
                const auto
            d_relative_permittivity_d2_temperature_at_pressure_fd = central_finite_difference <1> (
                [=](auto p, auto t)
                {
                        const auto
                    d = r6_inverse::density_pt (p, t);
                        const auto
                    dDdT = r6::d_density_d_temperature_at_pressure_dt (d, t);
                    return d_relative_permittivity_d_temperature_at_pressure_dt (d, t, dDdT);
                }
                , 1e-6
                , pressure
                , temperature
            );
            CHECK(
                d_relative_permittivity_d2_temperature_at_pressure 
                == 
                Approx { d_relative_permittivity_d2_temperature_at_pressure_fd }
            );
        }
    }
        /*
    SUBCASE ("Comparison with SUPCRT92")
    {
            struct
        data_supcrt_t {
                double
              T      // K
            , P      // bar
            , D      // g/cm3
            , e      //
            , dedP   // bar-1
            , dedT   // K-1
            , d2edT2 // K-2
            , Z      //
            , Q      // bar-1
            , Y      // K-1
            , X      // K-2
            ; 
        };
        // Computed using https://doi.org/10.1016/0098-3004(92)90029-Q
            constexpr auto
        data_supcrt = std::array <data_supcrt_t, 160> 
        {{ //{{{
            //  T                   P                        D                        e                   dedP                     dedT                      d2edT2                    Z                         Q                        Y                         X
              { 298.14999999999998, 3.1687373347492838E-002, 0.99701770223508457    , 78.241204546741571, 4.0626655443134216E-003, -0.35499122845632397    , 1.3501561525097775E-003 , -1.2780989323887472E-002, 6.6365140016952601E-007, -5.7989126410540784E-005, -3.0565647871740714E-007 }
            , { 298.14999999999998, 3.1687373347492838E-002, 0.99701770223508457    , 78.241204546741571, 4.0626655443134216E-003, -0.35499122845632397    , 1.3501561525097775E-003 , -1.2780989323887472E-002, 6.6365140016952601E-007, -5.7989126410540784E-005, -3.0565647871740714E-007 }
            , { 298.14999999999998, 1.0000000000000000     , 0.99706136430680647    , 78.245137972384654, 4.0616276653059422E-003, -0.35501086983686103    , 1.3507619216298378E-003 , -1.2780346816602632E-002, 6.6341515329474427E-007, -5.7986504436610182E-005, -3.0555857593385706E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 500.00000000000000     , 1.0238190627298411     , 89.752768749499637, 4.2222515101390098E-003, -0.40283396181990594    , 1.3792784807763418E-003 , -1.1141717564067625E-002, 5.2414131024441646E-007, -5.0006950095751946E-005, -2.7766791736256958E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 500.00000000000000     , 0.98027455396636209    , 57.117066991453981, 3.0416213844116254E-003, -0.25512141390136867    , 1.2320189090009709E-003 , -1.7507901800168115E-002, 9.3233793884300661E-007, -7.8201506081772699E-005, -3.2094945508319331E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 500.00000000000000     , 0.89701697900992761    , 36.749819335299271, 3.3635206544434066E-003, -0.16171336047640991    , 6.6491503944804582E-004 , -2.7211018124365875E-002, 2.4904835763866263E-006, -1.1973896096542180E-004, -5.6146573504214502E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 500.00000000000000     , 0.77664193565830542    , 23.187491566807974, 5.0308622907890982E-003, -0.11609293214150823    , 2.6775624570896437E-004 , -4.3126700321110309E-002, 9.3569625565799656E-006, -2.1592267017932768E-004, -1.6641191357379643E-006 }
            , { 673.14999999999998, 500.00000000000000     , 0.57799120425863060    , 12.263091178351589, 1.2910955573736692E-002, -0.10983494158804424    , -1.6581933950456527E-004, -8.1545508017206197E-002, 8.5853592372087410E-005, -7.3036610260620921E-004, -1.4185759217166840E-005 }
            , { 773.14999999999998, 500.00000000000000     , 0.25694656260393051    , 3.6787172821594751, 1.2888013263087235E-002, -3.1995161025406900E-002, 7.5487668428798828E-004 , -0.27183388211147924    , 9.5234246322747484E-004, -2.3642395333007861E-003, 1.4655274197264382E-005 }
            , { 873.14999999999998, 500.00000000000000     , 0.16398650391177608    , 2.2435374733246718, 4.3147740977730609E-003, -6.4147871667752402E-003, 6.9930580345690873E-005 , -0.44572467003107896    , 8.5721824745747376E-004, -1.2744288549784890E-003, 6.6053744580143197E-006 }
            , { 973.14999999999998, 500.00000000000000     , 0.12964453833608869    , 1.8270988314558776, 2.4699243238426689E-003, -2.7100611155287989E-003, 1.8887937156919698E-005 , -0.54731576791780623    , 7.3987706889706026E-004, -8.1181113742376677E-004, 3.2497148669953831E-006 }
            , { 1073.1500000000001, 500.00000000000000     , 0.11009099325078284    , 1.6262828933271440, 1.7376854999926188E-003, -1.4859051560654085E-003, 7.7788299417062536E-006 , -0.61489916920551380    , 6.5702060488377081E-004, -5.6182220801298934E-004, 1.9145297844332155E-006 }
            , { 1173.1500000000001, 500.00000000000000     , 9.6883012490996803E-002, 1.5086864538661957, 1.3612052903433259E-003, -9.2903726657519396E-004, 3.9327388544552626E-006 , -0.66282824866450962    , 5.9803368444053874E-004, -4.0816442857961334E-004, 1.2251256532032986E-006 }
            , { 1273.1500000000001, 500.00000000000000     , 8.7116662541745327E-002, 1.4321028496273420, 1.1387601059139039E-003, -6.3047666985379866E-004, 2.2435015184220617E-006 , -0.69827387066523705    , 5.5524393874544214E-004, -3.0741184876316685E-004, 8.2322753010029265E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 1000.0000000000000     , 1.0453061767596421     , 91.724270951299005, 3.6699776574315936E-003, -0.41762449152418096    , 1.8575311542682613E-003 , -1.0902239828441372E-002, 4.3620926251443867E-007, -4.9638359810403289E-005, -2.3122712450290179E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 1000.0000000000000     , 0.99970468524865497    , 58.552797577882870, 2.7175424504069547E-003, -0.25618508314063582    , 1.2796008704335233E-003 , -1.7078603266904017E-002, 7.9264922072658907E-007, -7.4723729332284110E-005, -2.8064267971419619E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 1000.0000000000000     , 0.92370628130415011    , 38.280560443319089, 2.8056303531337080E-003, -0.15885119979897472    , 7.0548500050075910E-004 , -2.6122919529369765E-002, 1.9145815812333617E-006, -1.0840115874574856E-004, -4.1822742849257258E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 1000.0000000000000     , 0.82320847049179835    , 25.265109567525062, 3.5157222795963515E-003, -0.10709764848833678    , 3.6596991773529147E-004 , -3.9580275610020192E-002, 5.5077242559666173E-006, -1.6777898520582883E-004, -8.4908712928133220E-007 }
            , { 673.14999999999998, 1000.0000000000000     , 0.69257906615633913    , 16.066967675285749, 5.1050008572527446E-003, -7.9302681412574891E-002, 2.2010203825710014E-004 , -6.2239497844898420E-002, 1.9775523065371201E-005, -3.0719916593003536E-004, -2.1799007469238102E-006 }
            , { 773.14999999999998, 1000.0000000000000     , 0.52821136324296836    , 9.2483373476487536, 7.2840879926274653E-003, -5.5973887956053493E-002, 2.8280914261119425E-004 , -0.10812754362320429    , 8.5162393257456434E-005, -6.5442238796222451E-004, -4.6150644521611551E-006 }
            , { 873.14999999999998, 1000.0000000000000     , 0.37392977167033914    , 5.1749872017192011, 6.2355648861587175E-003, -2.6134750643077662E-002, 2.4588406712895325E-004 , -0.19323719287031016    , 2.3283981343213514E-004, -9.7588760199370428E-004, -6.7540483247146455E-007 }
            , { 973.14999999999998, 1000.0000000000000     , 0.28235808180795285    , 3.4740112082866124, 3.8753643512760062E-003, -1.0563900961775499E-002, 8.6852054548253895E-005 , -0.28785169075294997    , 3.2110724862879437E-004, -8.7531000059540309E-004, 1.8730896484380283E-006 }
            , { 1073.1500000000001, 1000.0000000000000     , 0.23102723095144415    , 2.7342386842190547, 2.6059528430340032E-003, -5.1123759590979961E-003, 3.2664695356402406E-005 , -0.36573251844164334    , 3.4857296904026612E-004, -6.8383281442580348E-004, 1.8120292293412571E-006 }
            , { 1173.1500000000001, 1000.0000000000000     , 0.19845263919320996    , 2.3489510803350884, 1.9496107266644557E-003, -2.8849239424568519E-003, 1.4822776120375980E-005 , -0.42572193536586789    , 3.5334582261595926E-004, -5.2286121003033233E-004, 1.4021370296884426E-006 }
            , { 1273.1500000000001, 1000.0000000000000     , 0.17561269294506632    , 2.1202367588556319, 1.5759901983535571E-003, -1.8060156523778512E-003, 7.7263204909240321E-006 , -0.47164544045530837    , 3.5057810791701521E-004, -4.0174713709551917E-004, 1.0342998658505306E-006 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 1500.0000000000000     , 1.0643662697825380     , 93.428778659009822, 3.1562416343229962E-003, -0.42584897415085265    , 1.9794090026441767E-003 , -1.0703340173692453E-002, 3.6158374718593461E-007, -4.8785893365790972E-005, -2.1796878520552248E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 1500.0000000000000     , 1.0173089392254597     , 59.847125278777710, 2.4694823063281476E-003, -0.25752929097280336    , 1.3161122417610879E-003 , -1.6709240340982732E-002, 6.8947628114183838E-007, -7.1901846540879186E-005, -2.5134753399181971E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 1500.0000000000000     , 0.94640664072045966    , 39.587427317609603, 2.4443092832886351E-003, -0.15746819073499146    , 7.2857165395418650E-004 , -2.5260545273048645E-002, 1.5597018926354915E-006, -1.0047968839230187E-004, -3.3446457931969621E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 1500.0000000000000     , 0.85760019510667596    , 26.828718902802610, 2.8082148602475293E-003, -0.10327754203355863    , 3.9288907505442399E-004 , -3.7273490531653262E-002, 3.9014896828841841E-006, -1.4348484171259246E-004, -5.5884801572482966E-007 }
            , { 673.14999999999998, 1500.0000000000000     , 0.75097210663359948    , 18.152271569738900, 3.4898076196665474E-003, -7.2746860944239225E-002, 2.4195085361937977E-004 , -5.5089523983712849E-002, 1.0591062381562276E-005, -2.2077622215659342E-004, -1.0352752183381988E-006 }
            , { 773.14999999999998, 1500.0000000000000     , 0.62961761785547654    , 11.986441743779789, 4.2560163373098420E-003, -5.1251392532540740E-002, 1.9959081168087207E-004 , -8.3427594391716556E-002, 2.9622569591835979E-005, -3.5671807193609576E-004, -1.6613115886208959E-006 }
            , { 873.14999999999998, 1500.0000000000000     , 0.50831910707783701    , 7.8333607515458699, 4.4047372518327063E-003, -3.2164941444542815E-002, 1.7678156353296512E-004 , -0.12765912763594547    , 7.1783354918710646E-005, -5.2418731825433658E-004, -1.4237986690843424E-006 }
            , { 973.14999999999998, 1500.0000000000000     , 0.40972516023794303    , 5.4045253606077113, 3.6473732252718188E-003, -1.7519233318321344E-002, 1.1183353638777035E-004 , -0.18503012443770919    , 1.2487200571983757E-004, -5.9979104632747237E-004, -5.9799036918124571E-008 }
            , { 1073.1500000000001, 1500.0000000000000     , 0.34079679320310574    , 4.1052891195258994, 2.7602481831972077E-003, -9.4032440515308766E-003, 5.5720154102774217E-005 , -0.24358820314109456    , 1.6377991308103696E-004, -5.5794348595699229E-004, 7.5020652532369140E-007 }
            , { 1173.1500000000001, 1500.0000000000000     , 0.29336526191550005    , 3.3876123991422622, 2.1339896279180476E-003, -5.4128235805457389E-003, 2.7703015324001568E-005 , -0.29519315735566393    , 1.8595372250640791E-004, -4.7166803479496477E-004, 9.0672381547735180E-007 }
            , { 1273.1500000000001, 1500.0000000000000     , 0.25923722913081715    , 2.9592225838020711, 1.7302606495087230E-003, -3.3677141722031193E-003, 1.4803587934399220E-005 , -0.33792659108297934    , 1.9758604377176261E-004, -3.8457403514819761E-004, 8.1516515952966429E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 2000.0000000000000     , 1.0811314612399270     , 94.891715001269432, 2.7091218996277977E-003, -0.42841980426078669    , 1.8561480323670146E-003 , -1.0538327819100142E-002, 3.0086519860874174E-007, -4.7578741109637320E-005, -2.2348266611248343E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 2000.0000000000000     , 1.0334819571570697     , 61.030136555236830, 2.2689661640362692E-003, -0.25893859476915154    , 1.3436254925449393E-003 , -1.6385347574880901E-002, 6.0917116250804742E-007, -6.9519734271014376E-005, -2.2918044568430534E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 2000.0000000000000     , 0.96640772455103197    , 40.741783997213595, 2.1859698868391714E-003, -0.15682536694774446    , 7.4437253096215985E-004 , -2.4544826021079290E-002, 1.3169342452813395E-006, -9.4479204633934609E-005, -2.7890230837059391E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 2000.0000000000000     , 0.88562644399555135    , 28.118967317739443, 2.3832946921843257E-003, -0.10126588051923337    , 4.0468430265374418E-004 , -3.5563183693774161E-002, 3.0142482110670202E-006, -1.2807501321520094E-004, -4.1066215724617402E-007 }
            , { 673.14999999999998, 2000.0000000000000     , 0.79265545409106175    , 19.692248787987261, 2.7450824757419457E-003, -6.9910241337656789E-002, 2.4476326925981746E-004 , -5.0781401899107820E-002, 7.0788835722960399E-006, -1.8028108929828471E-004, -6.4886276392616781E-007 }
            , { 773.14999999999998, 2000.0000000000000     , 0.69117682650182932    , 13.791327720090734, 3.1052935475030831E-003, -4.9177641798889268E-002, 1.7946399158287970E-004 , -7.2509334873047365E-002, 1.6326402670208821E-005, -2.5855654871197376E-004, -9.0039104742632769E-007 }
            , { 873.14999999999998, 2000.0000000000000     , 0.58996425883977666    , 9.7076745334977321, 3.2121604243213510E-003, -3.3093318125229435E-002, 1.4302325977655274E-004 , -0.10301128210977363    , 3.4085275779470911E-005, -3.5116392886713489E-004, -8.7655903931950122E-007 }
            , { 973.14999999999998, 2000.0000000000000     , 0.50024877568452086    , 7.0491399420142820, 2.9365843355581918E-003, -2.0752645462777917E-002, 1.0266328047797319E-004 , -0.14186127786168640    , 5.9097650183953789E-005, -4.1763914868725964E-004, -3.9299690925082890E-007 }
            , { 1073.1500000000001, 2000.0000000000000     , 0.42869432940602653    , 5.4177509738520735, 2.4527448628681027E-003, -1.2538111586305077E-002, 6.3115828640222067E-005 , -0.18457843574323429    , 8.3563052685597515E-005, -4.2716341798354159E-004, 1.7316700694585824E-007 }
            , { 1173.1500000000001, 2000.0000000000000     , 0.37444903858203787    , 4.4286455559774565, 1.9948374127007687E-003, -7.6940222736714163E-003, 3.6073292143541134E-005 , -0.22580267202695289    , 1.0171046934185036E-004, -3.9229393413184245E-004, 4.7617475683981888E-007 }
            , { 1273.1500000000001, 2000.0000000000000     , 0.33328467272676005    , 3.8101339593374965, 1.6443710057641987E-003, -4.9303243864013066E-003, 2.0740069980782262E-005 , -0.26245796359713275    , 1.1327115271455790E-004, -3.3962136558399918E-004, 5.4972070604544315E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 2500.0000000000000     , 1.0959186504689860     , 96.152514537228967, 2.3487978751605483E-003, -0.42705929566138279    , 1.6158672032634911E-003 , -1.0400144029647954E-002, 2.5405301479393605E-007, -4.6192012818954517E-005, -2.3554459684769604E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 2500.0000000000000     , 1.0484794807435638     , 62.121448270497950, 2.1008018407228514E-003, -0.26029045376222476    , 1.3631753802203432E-003 , -1.6097499782130952E-002, 5.4437972897996193E-007, -6.7448934939239995E-005, -2.1198656410555525E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 2500.0000000000000     , 0.98442868298527297    , 41.783581779400215, 1.9893623878989176E-003, -0.15659738388590108    , 7.5635698190618008E-004 , -2.3932845328569017E-002, 1.1394691480358042E-006, -8.9696019531947731E-005, -2.3910227225050804E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 2500.0000000000000     , 0.90963179066018041    , 29.234237399490599, 2.0941371834692843E-003, -0.10011040275516775    , 4.1139792704851009E-004 , -3.4206467790995801E-002, 2.4503131426823855E-006, -1.1713742419865320E-004, -3.2088675204356003E-007 }
            , { 673.14999999999998, 2500.0000000000000     , 0.82587445341041776    , 20.946397732480467, 2.3041233003768917E-003, -6.8405648895658352E-002, 2.4440123020016329E-004 , -4.7740905752465167E-002, 5.2515441905688419E-006, -1.5590975014285281E-004, -4.6128595866430520E-007 }
            , { 773.14999999999998, 2500.0000000000000     , 0.73647933551276779    , 15.178084765783222, 2.4951550245786969E-003, -4.8194720363182661E-002, 1.6937493170705962E-004 , -6.5884465361160327E-002, 1.0830876050855769E-005, -2.0920184814866296E-004, -5.9333390607825130E-007 }
            , { 873.14999999999998, 2500.0000000000000     , 0.64765805969496526    , 11.130248572871039, 2.5357027635801873E-003, -3.3442593897259905E-002, 1.2810700665399669E-004 , -8.9845253091418664E-002, 2.0468622516999678E-005, -2.6995428656071785E-004, -5.8813931010421873E-007 }
            , { 973.14999999999998, 2500.0000000000000     , 0.56644119390621028    , 8.3682257250919800, 2.3716725045964606E-003, -2.2369723203415362E-002, 9.3772294731487665E-005 , -0.11949964459031229    , 3.3867874827286363E-005, -3.1944333962889314E-004, -3.6877139574066389E-007 }
            , { 1073.1500000000001, 2500.0000000000000     , 0.49747171102942173    , 6.5467662755385589, 2.0676840334345422E-003, -1.4571421452332057E-002, 6.3135494929448863E-005 , -0.15274716675565703    , 4.8242577260336683E-005, -3.3997598948394195E-004, -4.0340355770081083E-008 }
            , { 1173.1500000000001, 2500.0000000000000     , 0.44158649031742186    , 5.3630118227977439, 1.7353578744949639E-003, -9.4912505129692709E-003, 3.9888011148967839E-005 , -0.18646238961269454    , 6.0335309114186265E-005, -3.2999391191677901E-004, 2.1881437949327990E-007 }
            , { 1273.1500000000001, 2500.0000000000000     , 0.39699288596575899    , 4.5849781561647749, 1.4450274747074715E-003, -6.3217898546700426E-003, 2.4705454962817906E-005 , -0.21810354726672815    , 6.8738739291009031E-005, -3.0072221620608273E-004, 3.4594320828449452E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 3000.0000000000000     , 1.1091273722989445     , 97.254409120408667, 2.0715136144945994E-003, -0.42322654612982480    , 1.3310221790991793E-003 , -1.0282310170245555E-002, 2.1901264630325322E-007, -4.4746008524927537E-005, -2.4872306162776895E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 3000.0000000000000     , 1.0624798979592134     , 63.134837524946384, 1.9561516747477179E-003, -0.26151541750212487    , 1.3757233917315356E-003 , -1.5839115759264784E-002, 4.9075461399209637E-007, -6.5608357177001123E-005, -1.9838416117299463E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 3000.0000000000000     , 1.0009181384484733     , 42.737834313487454, 1.8331462655177650E-003, -0.15661706805478226    , 7.6597478473079466E-004 , -2.3398471543150098E-002, 1.0036264452130401E-006, -8.5746039052215836E-005, -2.0908750776881865E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 3000.0000000000000     , 0.93082544224467478    , 30.225776900145156, 1.8819250305530586E-003, -9.9428718673678348E-002, 4.1592824465842252E-004 , -3.3084343979102072E-002, 2.0599058631111834E-006, -1.0883207207109196E-004, -2.6074942134304423E-007 }
            , { 673.14999999999998, 3000.0000000000000     , 0.85387725091939526    , 22.020009706501689, 2.0076061474913801E-003, -6.7538459579777305E-002, 2.4339021598365117E-004 , -4.5413240653783056E-002, 4.1404114861548255E-006, -1.3928878139307153E-004, -3.5247763812435174E-007 }
            , { 773.14999999999998, 3000.0000000000000     , 0.77288538776996374    , 16.323423444020822, 2.1120139583102396E-003, -4.7721672124215138E-002, 1.6277217677033632E-004 , -6.1261658954653554E-002, 7.9263690772454333E-006, -1.7909899920474893E-004, -4.3631251002350603E-007 }
            , { 873.14999999999998, 3000.0000000000000     , 0.69258708698404059    , 12.284382033698703, 2.1099842543914268E-003, -3.3774433046178755E-002, 1.1945039807679802E-004 , -8.1404176234244813E-002, 1.3982105866195184E-005, -2.2381100590658097E-004, -4.3912818706606976E-007 }
            , { 973.14999999999998, 3000.0000000000000     , 0.61802344661618958    , 9.4487389846029579, 1.9733516556458266E-003, -2.3464572174450242E-002, 8.7803405403802975E-005 , -0.10583422842238886    , 2.2103282800132889E-005, -2.6282394882439956E-004, -3.2189452729245760E-007 }
            , { 1073.1500000000001, 3000.0000000000000     , 0.55259241928031078    , 7.4954832706993120, 1.7393481086301252E-003, -1.6036597605339594E-002, 6.1656328909102056E-005 , -0.13341367912981844    , 3.0959021864134729E-005, -2.8543876491811322E-004, -1.2395939167050341E-007 }
            , { 1173.1500000000001, 3000.0000000000000     , 0.49735112718026753    , 6.1637388748781179, 1.4716538639479625E-003, -1.0936017795659376E-002, 4.1395742027429043E-005 , -0.16223918960547692    , 3.8736217596727356E-005, -2.8785298999447562E-004, 6.8153568142369679E-008 }
            , { 1273.1500000000001, 3000.0000000000000     , 0.45156467008447576    , 5.2510389287162393, 1.2193149321828112E-003, -7.5548003923108916E-003, 2.7165269320400835E-005 , -0.19043850437507182    , 4.4220679983390538E-005, -2.7398861579486098E-004, 1.9680955905317346E-007 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 3500.0000000000000     , 1.1211323466978971     , 98.235313329551758, 1.8619457739315417E-003, -0.41776319195725997    , 1.0294502926395635E-003 , -1.0179638727728002E-002, 1.9294421391682141E-007, -4.3290729410114015E-005, -2.6152626446707063E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 3500.0000000000000     , 1.0756154958455162     , 64.080589491737499, 1.8295300859117599E-003, -0.26257879474657247    , 1.3824990037406100E-003 , -1.5605349575146140E-002, 4.4553985497560747E-007, -6.3945009175815339E-005, -1.8737072697767370E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 3500.0000000000000     , 1.0161773151696549     , 43.621393999150641, 1.7050481126236478E-003, -0.15678945970402602    , 7.7392187982889074E-004 , -2.2924531022999201E-002, 8.9606096390014778E-007, -8.2398211142317300E-005, -1.8560951692205796E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 3500.0000000000000     , 0.94992266573756734    , 31.124153677189554, 1.7180582566485648E-003, -9.9035499226960103E-002, 4.1934712496100881E-004 , -3.2129387689435733E-002, 1.7735473347618515E-006, -1.0223410354164326E-004, -2.1771659015995824E-007 }
            , { 673.14999999999998, 3500.0000000000000     , 0.87830306667217850    , 22.967347180111634, 1.7921112103529177E-003, -6.7027604735969443E-002, 2.4230408323907448E-004 , -4.3540074182617877E-002, 3.3973734289102115E-006, -1.2706678135707589E-004, -2.8231498317673058E-007 }
            , { 773.14999999999998, 3500.0000000000000     , 0.80363761016743118    , 17.309348863016631, 1.8461543028252384E-003, -4.7525354243526073E-002, 1.5785708118752298E-004 , -5.7772248275416785E-002, 6.1617849164408620E-006, -1.5862217501436484E-004, -3.4417190834965475E-007 }
            , { 873.14999999999998, 3500.0000000000000     , 0.72968242177982023    , 13.262084487552290, 1.8172530337789094E-003, -3.4154301018056540E-002, 1.1339158663219482E-004 , -7.5402927868435290E-002, 1.0332176631308467E-005, -1.9418774616302106E-004, -3.5549734656342009E-007 }
            , { 973.14999999999998, 3500.0000000000000     , 0.66033861666293892    , 10.360096064101919, 1.6868211372151893E-003, -2.4382590534871726E-002, 8.3449976966220088E-005 , -9.6524201495103282E-002, 1.5715980076568179E-005, -2.2717068135261290E-004, -2.9180009526389124E-007 }
            , { 1073.1500000000001, 3500.0000000000000     , 0.59827127001724223    , 8.2978240736435094, 1.4806306293256737E-003, -1.7252504371589750E-002, 6.0058541521503406E-005 , -0.12051352151177963    , 2.1503952074015180E-005, -2.5056690022167593E-004, -1.6967662061606997E-007 }
            , { 1173.1500000000001, 3500.0000000000000     , 0.54448192779003179    , 6.8405190958696069, 1.2420269395298268E-003, -1.2195561830228706E-002, 4.1939481516724218E-005 , -0.14618773604532628    , 2.6543176599975359E-005, -2.6062957339574317E-004, -3.3039934141778872E-008 }
            , { 1273.1500000000001, 3500.0000000000000     , 0.49867827494553552    , 5.8067191856090226, 1.0072646802970712E-003, -8.7003388304641160E-003, 2.8727686779438167E-005 , -0.17221428624933885    , 2.9873214535917863E-005, -2.5803256433152926E-004, 7.8766784089262440E-008 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 4000.0000000000000     , 1.1322387361854038     , 99.124840502972901, 1.7033252683891120E-003, -0.41102837411971266    , 7.2319291940236207E-004 , -1.0088288615909637E-002, 1.7335348866226666E-007, -4.1831823853712857E-005, -2.7331548839548218E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 4000.0000000000000     , 1.0879893475311142     , 64.966764616770888, 1.7173403409446977E-003, -0.26347012194232966    , 1.3850417875113576E-003 , -1.5392485771745732E-002, 4.0688707401649436E-007, -6.2423611937580207E-005, -1.7815689852008037E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 4000.0000000000000     , 1.0304203989380931     , 44.446284190800043, 1.5974457584301749E-003, -0.15705674042971379    , 7.8057070018565866E-004 , -2.2499068666959349E-002, 8.0863996766017420E-007, -7.9503392732847817E-005, -1.6674000500787131E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 4000.0000000000000     , 0.96738517848437933    , 31.949241078665299, 1.5868036281546346E-003, -9.8829537437060397E-002, 4.2211773410469821E-004 , -3.1299648011600768E-002, 1.5545406822804552E-006, -9.6820131887105767E-005, -1.8545796397714244E-007 }
            , { 673.14999999999998, 4000.0000000000000     , 0.90010395953870803    , 23.820452756057019, 1.6270512660986921E-003, -6.6736554151076932E-002, 2.4128281153850865E-004 , -4.1980730183464793E-002, 2.8674853872954012E-006, -1.1761528220651264E-004, -2.3380112661444680E-007 }
            , { 773.14999999999998, 4000.0000000000000     , 0.83045585166413061    , 18.180942141851574, 1.6491756943090973E-003, -4.7495946213102033E-002, 1.5390772261285465E-004 , -5.5002650148588975E-002, 4.9892372485379718E-006, -1.4368908347284359E-004, -2.8513183187014708E-007 }
            , { 873.14999999999998, 4000.0000000000000     , 0.76148818303019117    , 14.114505767494315, 1.6025401137532928E-003, -3.4580628874683488E-002, 1.0863006193754604E-004 , -7.0849097834016869E-002, 8.0441018036722626E-006, -1.7358074017346327E-004, -3.0526895496810508E-007 }
            , { 973.14999999999998, 4000.0000000000000     , 0.69635913062332955    , 11.147480358359639, 1.4723333815990691E-003, -2.5236226390228218E-002, 7.9909000569070341E-005 , -8.9706370215766940E-002, 1.1848209565286329E-005, -2.0308179020140903E-004, -2.7644719513492780E-007 }
            , { 1073.1500000000001, 4000.0000000000000     , 0.63726965869582797    , 8.9853737310946649, 1.2774949974372022E-003, -1.8362489373421689E-002, 5.8487312198235794E-005 , -0.11129197626353741    , 1.5822930374009952E-005, -2.2743603022479272E-004, -2.0515727787799008E-007 }
            , { 1173.1500000000001, 4000.0000000000000     , 0.58513830163246527    , 7.4122119971640101, 1.0507967519095968E-003, -1.3375097944462280E-002, 4.2014009157226838E-005 , -0.13491249311037115    , 1.9125951822026257E-005, -2.4344525088775324E-004, -1.1386525760937059E-007 }
            , { 1273.1500000000001, 4000.0000000000000     , 0.53987889752891893    , 6.2627030309670584, 8.2124299206534667E-004, -9.8193067911920232E-003, 2.9747602154571700E-005 , -0.15967546202579311    , 2.0938619242373706E-005, -2.5035553193306786E-004, -2.6613657206938701E-008 }
            , { 273.14999999999998, 6.1121173517060525E-003, 0.99977740556874362    , 87.488058559292782, 4.8672012647441093E-003, -0.38139453477208118    , 4.8855261543475866E-004 , -1.1430131339836233E-002, 6.3588963602088075E-007, -4.9828395972304728E-005, -3.7061441039725270E-007 }
            , { 273.14999999999998, 6.1128740766496379E-003, 0.99977740560747819    , 87.488058562989224, 4.8672012635992464E-003, -0.38139453480816499    , 4.8855261726064273E-004 , -1.1430131339353300E-002, 6.3588963581757305E-007, -4.9828395972808421E-005, -3.7061441019123713E-007 }
            , { 273.14999999999998, 4500.0000000000000     , 1.1426764339085893     , 99.944669185220064, 1.5809457653804771E-003, -0.40310978666506214    , 4.2557581326653536E-004 , -1.0005536144671949E-002, 1.5826967188180592E-007, -4.0355624503329992E-005, -2.8293034953374611E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 4500.0000000000000     , 1.0996850353677983     , 65.799927636092519, 1.6170929591566177E-003, -0.26419559059084280    , 1.3850747271134383E-003 , -1.5197585102684534E-002, 3.7349445126523676E-007, -6.1020355432062155E-005, -1.7010393546162650E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 4500.0000000000000     , 1.0438056275890537     , 45.221415913651938, 1.5053296513310285E-003, -0.15738190631605598    , 7.8614006292104734E-004 , -2.2113416393450630E-002, 7.3611099335882454E-007, -7.6960253385417027E-005, -1.5125709984051408E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 4500.0000000000000     , 0.98353069370483515    , 32.714802984750150, 1.4787198767170487E-003, -9.8750767077909099E-002, 4.2446343475545704E-004 , -3.0567202268225343E-002, 1.3816476165460995E-006, -9.2268159854727875E-005, -1.6043023281704751E-007 }
            , { 673.14999999999998, 4500.0000000000000     , 0.91988547312104274    , 24.599988209870595, 1.4957325514890134E-003, -6.6590687573844509E-002, 2.4034989195969268E-004 , -4.0650425986739139E-002, 2.4716339236237569E-006, -1.1003825666633825E-004, -1.9856598328323950E-007 }
            , { 773.14999999999998, 4500.0000000000000     , 0.85436529090571900    , 18.965823033067622, 1.4963210558422476E-003, -4.7575226980811035E-002, 1.5056723820581713E-004 , -5.2726422589542389E-002, 4.1598857156059645E-006, -1.3226272955357788E-004, -2.4496627018745895E-007 }
            , { 873.14999999999998, 4500.0000000000000     , 0.78947750134413686    , 14.872824794592024, 1.4373904894257464E-003, -3.5044036184235489E-002, 1.0460487022309850E-004 , -6.7236722936695567E-002, 6.4981217370691967E-006, -1.5842626965926075E-004, -2.7368729425265531E-007 }
            , { 973.14999999999998, 4500.0000000000000     , 0.72785141706804091    , 11.840346129583089, 1.3056498512732900E-003, -2.6066421144136785E-002, 7.6791187868749600E-005 , -8.4456990450769112E-002, 9.3131785012199769E-006, -1.8593134504367768E-004, -2.7090228883261238E-007 }
            , { 1073.1500000000001, 4500.0000000000000     , 0.67136869470154359    , 9.5821158545365606, 1.1152595549529147E-003, -1.9428994330029214E-002, 5.6900712590307122E-005 , -0.10436108425119486    , 1.2146554909507552E-005, -2.1160576066633587E-004, -2.3839767985104732E-007 }
            , { 1173.1500000000001, 4500.0000000000000     , 0.62087993930003038    , 7.8967954363120203, 8.9243525565238665E-004, -1.4529123321384427E-002, 4.1781626905710719E-005 , -0.12663364627652332    , 1.4311163484027425E-005, -2.3299018927701190E-004, -1.8733252429446870E-007 }
            , { 1273.1500000000001, 4500.0000000000000     , 0.57641093520626485    , 6.6323918105975412, 6.6167532307037462E-004, -1.0948676242497618E-002, 3.0389017016672996E-005 , -0.15077516958545090    , 1.5041965537535928E-005, -2.4889791863036041E-004, -1.3091751627508443E-007 }
            , { 373.14999999999998, 1.0132529555753815     , 0.95839258040271080    , 55.492383287125236, 3.5012616306491317E-003, -0.25475218725599080    , 1.1676051603589216E-003 , -1.8020491115435831E-002, 1.1369930496852090E-006, -8.2727741270927299E-005, -3.8040045141376108E-007 }
            , { 373.14999999999998, 5000.0000000000000     , 1.1107719416920934     , 66.585546810427601, 1.5269657827730718E-003, -0.26477170888550466    , 1.3842998938838852E-003 , -1.5018274203665404E-002, 3.4440493355998475E-007, -5.9718877682819536E-005, -1.6270712979200701E-007 }
            , { 473.14999999999998, 15.536411140040187     , 0.86474335979947781    , 34.909373099352855, 4.3515204668453517E-003, -0.16794016382173454    , 5.6918916883006321E-004 , -2.8645601774456898E-002, 3.5707293296814172E-006, -1.3780674436871061E-004, -8.5884693775718377E-007 }
            , { 473.14999999999998, 5000.0000000000000     , 1.0564538700464987     , 45.953617240273822, 1.4252550234024489E-003, -0.15774040093887043    , 7.9077056515972012E-004 , -2.1761072578277873E-002, 6.7492136352726888E-007, -7.4697064551189989E-005, -1.3834545663893040E-007 }
            , { 573.14999999999998, 85.831510925057927     , 0.71240751574492700    , 20.408321439728038, 9.6988771581897580E-003, -0.14492800008789641    , -5.0755159388936127E-004, -4.8999620226156435E-002, 2.3286643086986509E-005, -3.4796673432530587E-004, -6.1607262274285526E-006 }
            , { 573.14999999999998, 5000.0000000000000     , 0.99858802542107139    , 33.430809486384369, 1.3877673534809388E-003, -9.8761294840124206E-002, 4.2650134407267885E-004 , -2.9912527257447294E-002, 1.2417177276219066E-006, -8.8367585747188820E-005, -1.4049499168056827E-007 }
            , { 673.14999999999998, 5000.0000000000000     , 0.93805834647514175    , 25.320133881826806, 1.3882149983638638E-003, -6.6545685954654793E-002, 2.3949605006493924E-004 , -3.9494261944552231E-002, 2.1653332101884977E-006, -1.0379774311775592E-004, -1.7203164552807880E-007 }
            , { 773.14999999999998, 5000.0000000000000     , 0.87602854999326318    , 19.682248054290817, 1.3735572603301297E-003, -4.7729537785891653E-002, 1.4763506390784280E-004 , -5.0807204402750918E-002, 3.5456622786166776E-006, -1.2320769333094340E-004, -2.1645736950235651E-007 }
            , { 873.14999999999998, 5000.0000000000000     , 0.81457739315213495    , 15.557439042033527, 1.3057141212094473E-003, -3.5536382371750781E-002, 1.0103602708096215E-004 , -6.4277931431913168E-002, 5.3947569729195760E-006, -1.4682398197146166E-004, -2.5330644059420308E-007 }
            , { 973.14999999999998, 5000.0000000000000     , 0.75593556211420232    , 12.458601034084653, 1.1719657717582409E-003, -2.6889771671455488E-002, 7.3903733111826183E-005 , -8.0265833801416941E-002, 7.5505114578707316E-006, -1.7324015256883700E-004, -2.7168632539799863E-007 }
            , { 1073.1500000000001, 5000.0000000000000     , 0.70174792027179955    , 10.105591902969483, 9.8289396415440810E-004, -2.0480268897011399E-002, 5.5258398766788130E-005 , -9.8955114119159568E-002, 9.6246103468073420E-006, -2.0054514029003306E-004, -2.7176395688816201E-007 }
            , { 1173.1500000000001, 5000.0000000000000     , 0.65281273021945729    , 8.3089883348774229, 7.6014807044347222E-004, -1.5684108440761204E-002, 4.1303682248813597E-005 , -0.12035159512770605    , 1.1010369629128786E-005, -2.2717656986930598E-004, -2.5937692820215993E-007 }
            , { 1273.1500000000001, 5000.0000000000000     , 0.60922636458571988    , 6.9282160498160801, 5.2511453081937470E-004, -1.2107364753703453E-002, 3.0729046587938717E-005 , -0.14433730022413874    , 1.0939845573803359E-005, -2.5223583225653622E-004, -2.4140050125128942E-007 }
        }}; //}}}
        for (auto [T , P , d, e , dedP , dedT , d2edT2 , z , q , y , x]: data_supcrt)
        {
            if (P < 1.) continue;
            // bar -> Pa
            P *= 1e5;
            dedP /= 1e5;
            q /= 1e5;
            d *= 1e3;
            // TODO: We need an intial guess here. Investigate why.
                const auto
            D = r6_inverse::density_pt (P, T, 1000.); 
            INFO("T= ", T, ", P= ", P, ", D= ", D);
            CHECK (D == Approx { d }.scale (d).epsilon (1e-2));
                const auto
            E = relative_permittivity_dt (D, T);
            CHECK (E == Approx { e }.scale (e).epsilon (1e-1));
                const auto
            d_D_d_P = 1. / r6::d_pressure_d_density_dt (D, T);
            CHECK (d_relative_permittivity_d_pressure_at_temperature_dt (D, T, d_D_d_P)  == Approx { dedP }.scale (fabs (dedP)).epsilon (1e-1));
                const auto
            d_D_d_T = r6::d_density_d_temperature_dt (D, T);
            CHECK (d_relative_permittivity_d_temperature_at_pressure_dt (D, T, d_D_d_T)  == Approx { dedT }.scale (fabs (dedT)).epsilon (1e-1));
            CHECK (d_relative_permittivity_d2_temperature_at_pressure_dt (D, T, d_D_d_T) == Approx { d2edT2 }.scale (fabs (d2edT2)).epsilon (1));
                const auto
            Z = -1 / E;
                const auto
            Q = born::q (D, T, E, d_D_d_P);
                const auto
            Y = born::y (D, T, E, d_D_d_T);
                const auto
            X = born::x (D, T, E, d_D_d_T, Y);
            CHECK (Z == Approx { z }.scale (fabs (z)).epsilon (1));
            CHECK (Q == Approx { q }.scale (fabs (q)).epsilon (1));
            CHECK (Y == Approx { y }.scale (fabs (y)).epsilon (1));
            CHECK (X == Approx { x }.scale (fabs (x)).epsilon (1));
        }
    } // SUBCASE ("Comparison with SUPCRT92")
    // */
} // SUBCASE ("Derivatives")
} // TEST_CASE("r10.hpp")
