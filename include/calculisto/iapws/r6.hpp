#pragma once
#include "detail/common.hpp"
#include <cmath>

    namespace
calculisto::thermodynamics::h2o::iapws::r6
{
    inline namespace
r6_95_2018
{
    namespace
detail
{
    // Table 6.1.
    inline constexpr double
n_0_1 = -8.3204464837497;
    inline constexpr double
n_0_2 =  6.6832105275932;
    inline constexpr double
n_0_3 =  3.00632;
    inline constexpr array_t
n_0 {
      0.012436
    , 0.97315
    , 1.27950
    , 0.96956
    , 0.24873
};
    inline constexpr array_t
gamma_0 {
      1.28728967
    , 3.53734222
    , 7.74073708
    , 9.24437796
    , 27.5075105
};
    // Table 6.2.
    inline constexpr array_t
c_2
{
      1.0     // 8
    , 1.0     // 9
    , 1.0     // 10
    , 1.0     // 11
    , 1.0     // 12
    , 1.0     // 13
    , 1.0     // 14
    , 1.0     // 15
    , 1.0     // 16
    , 1.0     // 17
    , 1.0     // 18
    , 1.0     // 19
    , 1.0     // 20
    , 1.0     // 21
    , 1.0     // 22
    , 2.0     // 23
    , 2.0     // 24
    , 2.0     // 25
    , 2.0     // 26
    , 2.0     // 27
    , 2.0     // 28
    , 2.0     // 29
    , 2.0     // 30
    , 2.0     // 31
    , 2.0     // 32
    , 2.0     // 33
    , 2.0     // 34
    , 2.0     // 35
    , 2.0     // 36
    , 2.0     // 37
    , 2.0     // 38
    , 2.0     // 39
    , 2.0     // 40
    , 2.0     // 41
    , 2.0     // 42
    , 3.0     // 43
    , 3.0     // 44
    , 3.0     // 45
    , 3.0     // 46
    , 4.0     // 47
    , 6.0     // 48
    , 6.0     // 49
    , 6.0     // 50
    , 6.0     // 51
};
    inline constexpr array_t
d_1
{
      1.0    // 1
    , 1.0    // 2
    , 1.0    // 3
    , 2.0    // 4
    , 2.0    // 5
    , 3.0    // 6
    , 4.0    // 7
};
    inline constexpr array_t
d_2
{
       1.0   // 8
    ,  1.0   // 9
    ,  1.0   // 10
    ,  2.0   // 11
    ,  2.0   // 12
    ,  3.0   // 13
    ,  4.0   // 14
    ,  4.0   // 15
    ,  5.0   // 16
    ,  7.0   // 17
    ,  9.0   // 18
    , 10.0   // 19
    , 11.0   // 20
    , 13.0   // 21
    , 15.0   // 22
    ,  1.0   // 23
    ,  2.0   // 24
    ,  2.0   // 25
    ,  2.0   // 26
    ,  3.0   // 27
    ,  4.0   // 28
    ,  4.0   // 29
    ,  4.0   // 30
    ,  5.0   // 31
    ,  6.0   // 32
    ,  6.0   // 33
    ,  7.0   // 34
    ,  9.0   // 35
    ,  9.0   // 36
    ,  9.0   // 37
    ,  9.0   // 38
    ,  9.0   // 39
    , 10.0   // 40
    , 10.0   // 41
    , 12.0   // 42
    ,  3.0   // 43
    ,  4.0   // 44
    ,  4.0   // 45
    ,  5.0   // 46
    , 14.0   // 47
    ,  3.0   // 48
    ,  6.0   // 49
    ,  6.0   // 50
    ,  6.0   // 51
};
    inline constexpr array_t
d_3
{
      3.0    // 52
    , 3.0    // 53
    , 3.0    // 54
};
    inline constexpr array_t
t_1
{
      -0.5      // 1
    ,  0.875    // 2
    ,  1.0      // 3
    ,  0.5      // 4
    ,  0.75     // 5
    ,  0.375    // 6
    ,  1.0      // 7
};
    inline constexpr array_t
t_2
{
       4.0      // 8
    ,  6.0      // 9
    , 12.0      // 10
    ,  1.0      // 11
    ,  5.0      // 12
    ,  4.0      // 13
    ,  2.0      // 14
    , 13.0      // 15
    ,  9.0      // 16
    ,  3.0      // 17
    ,  4.0      // 18
    , 11.0      // 19
    ,  4.0      // 20
    , 13.0      // 21
    ,  1.0      // 22
    ,  7.0      // 23
    ,  1.0      // 24
    ,  9.0      // 25
    , 10.0      // 26
    , 10.0      // 27
    ,  3.0      // 28
    ,  7.0      // 29
    , 10.0      // 30
    , 10.0      // 31
    ,  6.0      // 32
    , 10.0      // 33
    , 10.0      // 34
    ,  1.0      // 35
    ,  2.0      // 36
    ,  3.0      // 37
    ,  4.0      // 38
    ,  8.0      // 39
    ,  6.0      // 40
    ,  9.0      // 41
    ,  8.0      // 42
    , 16.0      // 43
    , 22.0      // 44
    , 23.0      // 45
    , 23.0      // 46
    , 10.0      // 47
    , 50.0      // 48
    , 44.0      // 49
    , 46.0      // 50
    , 50.0      // 51
};
    inline constexpr array_t
t_3
{
      0.0        // 52
    , 1.0        // 53
    , 4.0        // 54
};
    inline constexpr array_t
n_1
{
       0.12533547935523e-1  // 1
    ,  0.78957634722828e1   // 2
    , -0.87803203303561e1   // 3
    ,  0.31802509345418     // 4
    , -0.26145533859358     // 5
    , -0.78199751687981e-2  // 6
    ,  0.88089493102134e-2  // 7
};
    inline constexpr array_t
n_2
{
      -0.66856572307965     // 8
    ,  0.20433810950965     // 9
    , -0.66212605039687e-4  // 10
    , -0.19232721156002     // 11
    , -0.25709043003438     // 12
    ,  0.16074868486251     // 13
    , -0.40092828925807e-1  // 14
    ,  0.39343422603254e-6  // 15
    , -0.75941377088144e-5  // 16
    ,  0.56250979351888e-3  // 17
    , -0.15608652257135e-4  // 18
    ,  0.11537996422951e-8  // 19
    ,  0.36582165144204e-6  // 20
    , -0.13251180074668e-11 // 21
    , -0.62639586912454e-9  // 22
    , -0.10793600908932     // 23
    ,  0.17611491008752e-1  // 24
    ,  0.22132295167546     // 25
    , -0.40247669763528     // 26
    ,  0.58083399985759     // 27
    ,  0.49969146990806e-2  // 28
    , -0.31358700712549e-1  // 29
    , -0.74315929710341     // 30
    ,  0.47807329915480     // 31
    ,  0.20527940895948e-1  // 32
    , -0.13636435110343     // 33
    ,  0.14180634400617e-1  // 34
    ,  0.83326504880713e-2  // 35
    , -0.29052336009585e-1  // 36
    ,  0.38615085574206e-1  // 37
    , -0.20393486513704e-1  // 38
    , -0.16554050063734e-2  // 39
    ,  0.19955571979541e-2  // 40
    ,  0.15870308324157e-3  // 41
    , -0.16388568342530e-4  // 42
    ,  0.43613615723811e-1  // 43
    ,  0.34994005463765e-1  // 44
    , -0.76788197844621e-1  // 45
    ,  0.22446277332006e-1  // 46
    , -0.62689710414685e-4  // 47
    , -0.55711118565645e-9  // 48
    , -0.19905718354408     // 49
    ,  0.31777497330738     // 50
    , -0.11841182425981     // 51
};
    inline constexpr array_t
n_3
{
      -0.31306260323435e2   // 52
    ,  0.31546140237781e2   // 53
    , -0.25213154341695e4   // 54
};
    inline constexpr array_t
n_4
{
      -0.14874640856724     // 55
    ,  0.31806110878444     // 56
};

    inline constexpr array_t
alpha
{
      20.0
    , 20.0
    , 20.0
};
    inline constexpr array_t
beta_1
{
      150.0
    , 150.0
    , 250.0
};
    inline constexpr array_t
gamma
{
      1.21
    , 1.21
    , 1.25
};
    inline constexpr array_t
epsilon
{
      1.0
    , 1.0
    , 1.0
};

    inline constexpr array_t
beta_2
{
      0.3
    , 0.3
};
    inline constexpr array_t
a
{
      3.5
    , 3.5
};
    inline constexpr array_t
b
{
      0.85
    , 0.95
};
    inline constexpr array_t
B
{
      0.2
    , 0.2
};
    inline constexpr array_t
C
{
      28.0
    , 32.0
};
    inline constexpr array_t
D
{
      700.0
    , 800.0
};
    inline constexpr array_t
A
{
      0.32
    , 0.32
};


    constexpr auto
phi_0 (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::log;
    return
          log (delta) + n_0_1 + n_0_2 * tau + n_0_3 * log (tau)
        + sum (n_0 * log (1. - exp (-gamma_0 * tau)))
    ;
}
    constexpr auto
phi_0_d (auto const& delta, auto const& /*tau*/) noexcept
{
    return 1. / delta;
}
    constexpr auto
phi_0_dd (auto const& delta, auto const& /*tau*/) noexcept
{
    return -1. / delta / delta;
}
    constexpr auto
phi_0_t (auto const& /*delta*/, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return
          n_0_2 + n_0_3 / tau
        + sum (n_0 * gamma_0 * (pow (1. - exp (-gamma_0 * tau), -1.) - 1.))
    ;
}
    constexpr auto
phi_0_tt (auto const& /*delta*/, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return
        - n_0_3 / tau / tau
        - sum (n_0 * gamma_0 * gamma_0 * exp (-gamma_0 * tau)
            * pow (1. - exp (-gamma_0 * tau), -2.))
    ;
}
// =============================================================================
    constexpr auto
phi_1_r (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * pow (delta, d_1) * pow (tau, t_1));
}
// =====================================
    constexpr auto
phi_1_r_d (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * d_1 * pow (delta, d_1 - 1) * pow (tau, t_1));
}
    constexpr auto
phi_1_r_dd (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * d_1 * (d_1 - 1) * pow (delta, d_1 - 2) * pow (tau, t_1));
}
    constexpr auto
phi_1_r_ddd (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (
          n_1 * d_1 * (d_1 - 1) * (d_1 - 2) * pow (delta, d_1 - 3)
        * pow (tau, t_1)
    );
}
// =====================================
    constexpr auto
phi_1_r_t (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * pow (delta, d_1) * t_1 * pow (tau, t_1 - 1));
}
    constexpr auto
phi_1_r_tt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * pow (delta, d_1) * t_1 * (t_1 - 1) * pow (tau, t_1 - 2));
}
    constexpr auto
phi_1_r_ttt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (
          n_1 * pow (delta, d_1) * t_1 * (t_1 - 1) * (t_1 - 2)
        * pow (tau, t_1 - 3)
    );
}
// =====================================
    constexpr auto
phi_1_r_dt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (n_1 * d_1 * pow (delta, d_1 - 1) * t_1 * pow (tau, t_1 - 1));
}
    constexpr auto
phi_1_r_ddt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (
          n_1 * d_1 * (d_1 - 1) * pow (delta, d_1 - 2) * t_1
        * pow (tau, t_1 - 1)
    );
}
    constexpr auto
phi_1_r_dtt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return sum (
          n_1 * d_1 * pow (delta, d_1 - 1) * t_1 * (t_1 - 1)
        * pow (tau, t_1 - 2)
    );
}

// =============================================================================
    constexpr auto
phi_2_r (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2) * pow (tau, t_2) * exp (-pow (delta, c_2))
    );
}
// =====================================
    constexpr auto
phi_2_r_d (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 1) * pow (tau, t_2) * (
            d_2 - c_2 * pow (delta, c_2)
        ) * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_dd (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 2) * pow (tau, t_2) * (
            d_2 * (d_2 - 1)
          - c_2 * (2 * d_2 + c_2 - 1) * pow (delta, c_2)
          + c_2 * c_2 * pow (delta, 2 * c_2)
        ) * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_ddd (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 3) * pow (tau, t_2) * (
              d_2 * (d_2 - 1) * (d_2 - 2) 
            - c_2 * (3 * d_2 * (d_2 + c_2 - 2) + (c_2 - 1) * (c_2 - 2))
              * pow (delta, c_2)
            + 3 * pow (c_2, 2) * (d_2 + c_2 - 1) * pow (delta, 2 * c_2) 
            - pow (c_2, 3) * pow (delta, 3 * c_2)
        ) * exp (-pow (delta, c_2))
    );
}
// =====================================
    constexpr auto
phi_2_r_t (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2) * t_2 * pow (tau, t_2 - 1)
      * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_tt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2) * t_2 * (t_2 - 1) * pow (tau, t_2 - 2)
      * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_ttt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2) * t_2 * (t_2 - 1) * (t_2 - 2)
      * pow (tau, t_2 - 3) * exp (-pow (delta, c_2))
    );
}
// =====================================
    constexpr auto
phi_2_r_dt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 1) * t_2 * pow (tau, t_2 - 1) * (
            d_2 - c_2 * pow (delta, c_2)
        ) * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_dtt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 1) * t_2 * (t_2 - 1) * pow (tau, t_2 - 2) * (
            d_2 - c_2 * pow (delta, c_2)
        ) * exp (-pow (delta, c_2))
    );
}
    constexpr auto
phi_2_r_ddt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_2 * pow (delta, d_2 - 2) * t_2 * pow (tau, t_2 - 1) * (
            d_2 * (d_2 - 1)
          - c_2 * (2 * d_2 + c_2 - 1) * pow (delta, c_2)
          + c_2 * c_2 * pow (delta, 2 * c_2)
        ) * exp (-pow (delta, c_2))
    );
}
// =============================================================================
    constexpr auto
phi_3_r (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3) * exp (-alpha * pow (delta - epsilon, 2.0)) 
        * pow (tau, t_3) * exp (- beta_1 * pow (tau - gamma, 2.0))
    );
}
// =====================================
    constexpr auto
phi_3_r_d (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 1) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              d_3 - 2 * alpha * delta * (delta - epsilon)
          )
        * pow (tau, t_3) * exp (- beta_1 * pow (tau - gamma, 2.0))
    );
}
    constexpr auto
phi_3_r_dd (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 2) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              pow (delta, 2)
            * (4 * pow (alpha, 2) * pow (delta - epsilon, 2) - 2 * alpha)
            - 4 * alpha * d_3 * delta * (delta - epsilon)
            + d_3 * (d_3 - 1)
          )
        * pow (tau, t_3) * exp (- beta_1 * pow (tau - gamma, 2.0))
    );
}
    constexpr auto
phi_3_r_ddd (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 3) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              pow (delta, 3)
            * (
                    -8 * pow (alpha, 3) * pow (delta - epsilon, 3)
                  + 12 * pow (alpha, 2) * (delta - epsilon)
              )
            + 3 * d_3 * pow (delta, 2)
              * (4 * pow (alpha, 2) * pow (delta - epsilon, 2) - 2 * alpha)
            - 6 * alpha * d_3 * (d_3 - 1) * delta * (delta - epsilon)
            + d_3 * (d_3 - 1) * (d_3 - 2)
          )
        * pow (tau, t_3) * exp (- beta_1 * pow (tau - gamma, 2.0))
    );
}
// =====================================
    constexpr auto
phi_3_r_t (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3) * exp (-alpha * pow (delta - epsilon, 2.0)) 
        * pow (tau, t_3 - 1) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              t_3 - 2 * beta_1 * tau * (tau - gamma)
          )
    );
}
    constexpr auto
phi_3_r_tt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3) * exp (-alpha * pow (delta - epsilon, 2.0)) 
        * pow (tau, t_3 - 2) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              pow (tau, 2)
            * (4 * pow (beta_1, 2) * pow (tau - gamma, 2) - 2 * beta_1)
            - 4 * beta_1 * t_3 * tau * (tau - gamma)
            + t_3 * (t_3 - 1)
          )
    );
}
    constexpr auto
phi_3_r_ttt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3) * exp (-alpha * pow (delta - epsilon, 2.0)) 
        * pow (tau, t_3 - 3) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              pow (tau, 3)
            * (
                    -8 * pow (beta_1, 3) * pow (tau - gamma, 3)
                  + 12 * pow (beta_1, 2) * (tau - gamma)
              )
            + 3 * t_3 * pow (tau, 2)
              * (4 * pow (beta_1, 2) * pow (tau - gamma, 2) - 2 * beta_1)
            - 6 * beta_1 * t_3 * (t_3 - 1) * tau * (tau - gamma)
            + t_3 * (t_3 - 1) * (t_3 - 2)
          )
    );
}
// =====================================
    constexpr auto
phi_3_r_dt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 1) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              d_3 - 2 * alpha * delta * (delta - epsilon)
          )
        * pow (tau, t_3 - 1) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              t_3 - 2 * beta_1 * tau * (tau - gamma)
          )
    );
}
    constexpr auto
phi_3_r_dtt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 1) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              d_3 - 2 * alpha * delta * (delta - epsilon)
          )
        * pow (tau, t_3 - 2) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              pow (tau, 2)
            * (4 * pow (beta_1, 2) * pow (tau - gamma, 2) - 2 * beta_1)
            - 4 * beta_1 * t_3 * tau * (tau - gamma)
            + t_3 * (t_3 - 1)
          )
    );
}
    constexpr auto
phi_3_r_ddt (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return sum (
        n_3 
        * pow (delta, d_3 - 2) * exp (-alpha * pow (delta - epsilon, 2.0)) * (
              pow (delta, 2)
            * (4 * pow (alpha, 2) * pow (delta - epsilon, 2) - 2 * alpha)
            - 4 * alpha * d_3 * delta * (delta - epsilon)
            + d_3 * (d_3 - 1)
          )
        * pow (tau, t_3 - 1) * exp (- beta_1 * pow (tau - gamma, 2.0)) * (
              t_3 - 2 * beta_1 * tau * (tau - gamma)
          )
    );
}
// =============================================================================
    constexpr auto
Theta (auto const& delta, auto const& tau) noexcept
{
        using std::pow, std::fabs;
    // This (as written in the IAPWS document)
    //   return (1. - tau) + A * pow (pow (delta - 1., 2.), 1. / (2. * beta_2));
    // is not equivalent to this
    //   return (1. - tau) + A * pow (delta - 1., 1. / beta_2);
    // The latter brings you into complex territory when delta < 1.
    // You need to do that:
    return (1. - tau) + A * pow (fabs (delta - 1.), 1. / beta_2);
}
/*
    auto
Theta_d (auto const& delta, auto const&) noexcept
{
        using std::pow, std::fabs;
    return A / beta_2 * pow (fabs (delta - 1.), 1 / beta_2) / (delta - 1);
}
    auto
Theta_dd (auto const& delta, auto const&) noexcept
{
        using std::pow, std::fabs;
    return - A / beta_2 / beta_2 * (beta_2 - 1)
        * pow (fabs (delta - 1.), 1 / beta_2) / (delta - 1) / (delta - 1);
}
    auto
Theta_ddd (auto const& delta, auto const&) noexcept
{
        using std::pow, std::fabs;
    return A / pow (beta_2, 3) * (beta_2 - 1) * (2 * beta_2 - 1)
        * pow (fabs (delta - 1.), 1 / beta_2) / pow ((delta - 1), 3);
}
    auto
Theta_t (auto const& delta, auto const&) noexcept
{
        using std::pow, std::fabs;
    return A / beta_2 * pow (fabs (delta - 1.), 1 / beta_2) / (delta - 1);
}
*/
    constexpr auto
Delta (auto const& delta, auto const& tau) noexcept
{
        using std::pow, std::fabs;
    return
          pow (Theta (delta, tau), 2)
        + B * pow (fabs (delta - 1), 2 * a);
    ;
}
    constexpr auto
Delta_d (auto const& delta, auto const& tau) noexcept
{
        using std::pow, std::fabs;
    return (delta - 1 < 0 ? -1 : 1) * (
          2 * Theta (delta, tau) * A / beta_2
        * pow (fabs (delta - 1), 1 / beta_2 - 1)
        + 2 * a * B * pow (fabs (delta - 1), 2 * a - 1)
    );
}
    constexpr auto
Delta_dd (auto const& delta, auto const& tau) noexcept
{
        using std::pow, std::fabs;
    return 
          2 * pow (A, 2) * pow (1 / beta_2, 2)
        * pow (fabs (delta - 1), 2 / beta_2 - 2)
        + 2 * Theta (delta, tau) * A / beta_2 * (1 / beta_2 - 1)
          * pow (fabs (delta - 1), 1 / beta_2 - 2)
        + 2 * a * (2 * a - 1) * B * pow (fabs (delta - 1), 2 * a - 2)
    ;
}
    constexpr auto
Delta_ddd (auto const& delta, auto const& tau) noexcept
{
        using std::pow, std::fabs;
    return (delta - 1 < 0 ? -1 : 1) * (
          6 * pow (A, 2) * pow (1 / beta_2, 2) * (1 / beta_2 - 1)
        * pow (fabs (delta - 1), 2 / beta_2 - 3)
        + 2 * A / beta_2 * (1 / beta_2 - 1) * (1 / beta_2 - 2)
          * Theta (delta, tau) * pow (fabs (delta - 1), 1 / beta_2 - 3)
        + 2 * a * (2 * a - 1) * (2 * a - 2) * B
          * pow (fabs (delta - 1), 2 * a - 3)
);
}
    constexpr auto
Delta_t (auto const& delta, auto const& tau) noexcept
{
    return - 2 * Theta (delta, tau);
}
    constexpr auto
Delta_tt (auto const&, auto const&) noexcept
{
    return array_t { 2., 2. };
}
    constexpr auto
Delta_ttt (auto const&, auto const&) noexcept
{
    return array_t { 0., 0. };
}
    constexpr auto
Delta_dt (auto const& delta, auto const& /*tau*/) noexcept
{
        using std::pow, std::fabs;
    return (delta - 1 < 0 ? -1 : 1) * (
        - 2 * A / beta_2 * pow (fabs (delta - 1), 1 / beta_2 - 1)
);
    // return - 2 * Theta_d (delta, tau);
}
    constexpr auto
Delta_ddt (auto const& delta, auto const& /*tau*/) noexcept
{
        using std::pow, std::fabs;
    return -2 * A / beta_2 * (1 / beta_2 - 1)
        * pow (fabs (delta - 1), 1 / beta_2 - 2);
    // return - 2 * Theta_dd (delta, tau);
}
    constexpr auto
Delta_dtt (auto const&, auto const&) noexcept
{
    return array_t { 0., 0. };
}
    constexpr auto
Psi (auto const& delta, auto const& tau) noexcept
{
        using std::exp, std::pow;
    return exp (-C * pow (delta - 1, 2) - D * pow (tau - 1, 2));
}
    constexpr auto
Psi_d (auto const& delta, auto const& tau) noexcept
{
    return -2 * C * (delta - 1) * Psi (delta, tau);
}
    constexpr auto
Psi_t (auto const& delta, auto const& tau) noexcept
{
    return -2 * D * (tau - 1) * Psi (delta, tau);
}
    constexpr auto
Psi_tt (auto const& delta, auto const& tau) noexcept
{
    return 2 * D * (2 * D * tau * tau - 4 * D * tau + 2 * D - 1)
        * Psi (delta, tau);
}
    constexpr auto
Psi_ttt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return 4 * pow (D, 2) * (3 * (tau - 1) - 2 * D * pow (tau - 1, 3))
        * Psi (delta, tau);
}
    constexpr auto
Psi_dd (auto const& delta, auto const& tau) noexcept
{
    return 2 * C * (
          2 * delta * delta * C
        - 4 * delta * C
        + 2 * C
        - 1
    ) * Psi (delta, tau);
}
    constexpr auto
Psi_ddd (auto const& delta, auto const& tau) noexcept
{
    return - 4 * C * C * (
          2 * delta * delta * C
        - 4 * delta * C
        + 2 * C
        - 3
    ) * (delta - 1) * Psi (delta, tau);
}
    constexpr auto
Psi_dt (auto const& delta, auto const& tau) noexcept
{
    return 4 * C * D * (tau - 1) * (delta - 1) * Psi (delta, tau);
}
    constexpr auto
Psi_dtt (auto const& delta, auto const& tau) noexcept
{
    return - 4 * C * D * (2 * D * tau * tau - 4 * D * tau + 2 * D - 1)
    * (delta - 1) * Psi (delta, tau);
}
    constexpr auto
Psi_ddt (auto const& delta, auto const& tau) noexcept
{
    return - 4 * C * D * (tau - 1) * (
          2 * delta * delta * C
        - 4 * delta * C
        + 2 * C
        - 1
    ) * Psi (delta, tau);
}
    constexpr auto
Delta_b (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return pow (Delta (delta, tau), b);
}
    constexpr auto
Delta_b_d (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return b * pow (Delta (delta, tau), b - 1) * Delta_d (delta, tau);
}
    constexpr auto
Delta_b_dd (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return 
          b * (b - 1) * pow (Delta (delta, tau), b - 2)
        * pow (Delta_d (delta, tau), 2)
        + b * pow (Delta (delta, tau), b - 1) * Delta_dd (delta, tau)
    ;
}
    constexpr auto
Delta_b_ddd (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return
          b * (b - 1) * (b - 2) * pow (Delta (delta, tau), b - 3)
        * pow (Delta_d (delta, tau), 3)
        + 3 * b * (b - 1) * pow (Delta (delta, tau), b - 2)
          * Delta_d (delta, tau) * Delta_dd (delta, tau)
        + b * pow (Delta (delta, tau), b - 1) * Delta_ddd (delta, tau)
    ;
}
    constexpr auto
Delta_b_t (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return b * pow (Delta (delta, tau), b - 1) * Delta_t (delta, tau);
}
    constexpr auto
Delta_b_tt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return 
          b * (b - 1) * pow (Delta (delta, tau), b - 2)
        * pow (Delta_t (delta, tau), 2)
        + b * pow (Delta (delta, tau), b - 1) * Delta_tt (delta, tau)
    ;
}
    constexpr auto
Delta_b_ttt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return
          b * (b - 1) * (b - 2) * pow (Delta (delta, tau), b - 3)
        * pow (Delta_t (delta, tau), 3)
        + 3 * b * (b - 1) * pow (Delta (delta, tau), b - 2)
          * Delta_t (delta, tau) * Delta_tt (delta, tau)
    ;
}
    constexpr auto
Delta_b_dt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return 
          b * (b - 1) * pow (Delta (delta, tau), b - 2) * Delta_d (delta, tau)
        * Delta_t (delta, tau)
        + b * pow (Delta (delta, tau), b - 1) * Delta_dt (delta, tau)
    ;
}
    constexpr auto
Delta_b_ddt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return
          b * (b - 1) * (b - 2) * pow (Delta (delta, tau), b - 3)
        * pow (Delta_d (delta, tau), 2) * Delta_t (delta, tau)
        + 2 * b * (b - 1) * pow (Delta (delta, tau), b - 2)
          * Delta_d (delta, tau) * Delta_dt (delta, tau)
        + b * (b - 1) * pow (Delta (delta, tau), b - 2) * Delta_dd (delta, tau)
          * Delta_t (delta, tau)
        + b * pow (Delta (delta, tau), b - 1) * Delta_ddt (delta, tau)
    ;
}
    constexpr auto
Delta_b_dtt (auto const& delta, auto const& tau) noexcept
{
        using std::pow;
    return
          b * (b - 1) * (b - 2) * pow (Delta (delta, tau), b - 3)
        * Delta_d (delta, tau) * pow (Delta_t (delta, tau), 2)
        + 2 * b * (b - 1) * pow (Delta (delta, tau), b - 2)
          * Delta_t (delta, tau) * Delta_dt (delta, tau)
        + b * (b - 1) * pow (Delta (delta, tau), b - 2) * Delta_d (delta, tau)
          * Delta_tt (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi (auto const& delta, auto const& tau) noexcept
{
    return Delta_b (delta, tau) * Psi (delta, tau);
}
// =====================================
    constexpr auto
Delta_b_Psi_d (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_d (delta, tau) * Psi (delta, tau) 
        + Delta_b (delta, tau) * Psi_d (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_dd (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_dd (delta, tau) * Psi (delta, tau) 
        + 2 * Delta_b_d (delta, tau) * Psi_d (delta, tau)
        + Delta_b (delta, tau) * Psi_dd (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_ddd (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_ddd (delta, tau) * Psi (delta, tau) 
        + 3 * Delta_b_dd (delta, tau) * Psi_d (delta, tau)
        + 3 * Delta_b_d (delta, tau) * Psi_dd (delta, tau)
        + Delta_b (delta, tau) * Psi_ddd (delta, tau)
    ;
}
// =====================================
    constexpr auto
Delta_b_Psi_t (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_t (delta, tau) * Psi (delta, tau) 
        + Delta_b (delta, tau) * Psi_t (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_tt (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_tt (delta, tau) * Psi (delta, tau) 
        + 2 * Delta_b_t (delta, tau) * Psi_t (delta, tau)
        + Delta_b (delta, tau) * Psi_tt (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_ttt (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_ttt (delta, tau) * Psi (delta, tau) 
        + 3 * Delta_b_tt (delta, tau) * Psi_t (delta, tau)
        + 3 * Delta_b_t (delta, tau) * Psi_tt (delta, tau)
        + Delta_b (delta, tau) * Psi_ttt (delta, tau)
    ;
}
// =====================================
    constexpr auto
Delta_b_Psi_dt (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_dt (delta, tau) * Psi (delta, tau) 
        + Delta_b_t (delta, tau) * Psi_d (delta, tau)
        + Delta_b_d (delta, tau) * Psi_t (delta, tau)
        + Delta_b (delta, tau) * Psi_dt (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_ddt (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_ddt (delta, tau) * Psi (delta, tau) 
        + Delta_b_dd (delta, tau) * Psi_t (delta, tau)
        + 2 * Delta_b_dt (delta, tau) * Psi_d (delta, tau)
        + 2 * Delta_b_d (delta, tau) * Psi_dt (delta, tau)
        + Delta_b_t (delta, tau) * Psi_dd (delta, tau)
        + Delta_b (delta, tau) * Psi_ddt (delta, tau)
    ;
}
    constexpr auto
Delta_b_Psi_dtt (auto const& delta, auto const& tau) noexcept
{
    return
          Delta_b_dtt (delta, tau) * Psi (delta, tau) 
        + 2 * Delta_b_dt (delta, tau) * Psi_t (delta, tau)
        + Delta_b_d (delta, tau) * Psi_tt (delta, tau)
        + Delta_b_tt (delta, tau) * Psi_d (delta, tau)
        + 2 * Delta_b_t (delta, tau) * Psi_dt (delta, tau)
        + Delta_b (delta, tau) * Psi_dtt (delta, tau)
    ;
}
// =============================================================================
    constexpr auto
phi_4_r (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * delta * Delta_b_Psi (delta, tau));
}
// =====================================
    constexpr auto
phi_4_r_d (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          Delta_b_Psi (delta, tau)
        + delta * Delta_b_Psi_d (delta, tau)
    ));
}
    constexpr auto
phi_4_r_dd (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          2 * Delta_b_Psi_d (delta, tau)
        + delta * Delta_b_Psi_dd (delta, tau)
    ));
}
    constexpr auto
phi_4_r_ddd (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          3 * Delta_b_Psi_dd (delta, tau)
        + delta * Delta_b_Psi_ddd (delta, tau)
    ));
}
// =====================================
    constexpr auto
phi_4_r_t (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * delta * Delta_b_Psi_t (delta, tau));
}
    constexpr auto
phi_4_r_tt (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * delta * Delta_b_Psi_tt (delta, tau));
}
    constexpr auto
phi_4_r_ttt (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * delta * Delta_b_Psi_ttt (delta, tau));
}
// =====================================
    constexpr auto
phi_4_r_dt (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          Delta_b_Psi_t (delta, tau)
        + delta * Delta_b_Psi_dt (delta, tau)
    ));
}
    constexpr auto
phi_4_r_ddt (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          2 * Delta_b_Psi_dt (delta, tau)
        + delta * Delta_b_Psi_ddt (delta, tau)
    ));
}
    constexpr auto
phi_4_r_dtt (auto const& delta, auto const& tau) noexcept
{
    return sum (n_4 * (
          Delta_b_Psi_tt (delta, tau)
        + delta * Delta_b_Psi_dtt (delta, tau)
    ));
}
// =============================================================================
    constexpr auto
phi_r (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r (delta, tau) 
        + phi_2_r (delta, tau) 
        + phi_3_r (delta, tau) 
        + phi_4_r (delta, tau) 
    ;
}
// =====================================
    constexpr auto
phi_r_d (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_d (delta, tau) 
        + phi_2_r_d (delta, tau) 
        + phi_3_r_d (delta, tau) 
        + phi_4_r_d (delta, tau) 
    ;
}
    constexpr auto
phi_r_dd (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_dd (delta, tau) 
        + phi_2_r_dd (delta, tau) 
        + phi_3_r_dd (delta, tau) 
        + phi_4_r_dd (delta, tau) 
    ;
}
    constexpr auto
phi_r_ddd (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_ddd (delta, tau) 
        + phi_2_r_ddd (delta, tau) 
        + phi_3_r_ddd (delta, tau) 
        + phi_4_r_ddd (delta, tau) 
    ;
}
// =====================================
    constexpr auto
phi_r_t (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_t (delta, tau) 
        + phi_2_r_t (delta, tau) 
        + phi_3_r_t (delta, tau) 
        + phi_4_r_t (delta, tau) 
    ;
}
    constexpr auto
phi_r_tt (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_tt (delta, tau) 
        + phi_2_r_tt (delta, tau) 
        + phi_3_r_tt (delta, tau) 
        + phi_4_r_tt (delta, tau) 
    ;
}
    constexpr auto
phi_r_ttt (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_ttt (delta, tau) 
        + phi_2_r_ttt (delta, tau) 
        + phi_3_r_ttt (delta, tau) 
        + phi_4_r_ttt (delta, tau) 
    ;
}
// =====================================
    constexpr auto
phi_r_dt (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_dt (delta, tau) 
        + phi_2_r_dt (delta, tau) 
        + phi_3_r_dt (delta, tau) 
        + phi_4_r_dt (delta, tau) 
    ;
}
    constexpr auto
phi_r_ddt (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_ddt (delta, tau) 
        + phi_2_r_ddt (delta, tau) 
        + phi_3_r_ddt (delta, tau) 
        + phi_4_r_ddt (delta, tau) 
    ;
}
    constexpr auto
phi_r_dtt (auto const& delta, auto const& tau) noexcept
{
    return 
          phi_1_r_dtt (delta, tau) 
        + phi_2_r_dtt (delta, tau) 
        + phi_3_r_dtt (delta, tau) 
        + phi_4_r_dtt (delta, tau) 
    ;
}

// These are for the derivatives of the density
    constexpr auto
d_density_d_temperature_at_pressure_numerator (
      auto const& delta
    , auto const& tau
) noexcept {
    return 
          1 
        + delta * phi_r_d (delta, tau) 
        - delta * tau * phi_r_dt (delta, tau)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_denominator (
      auto const& delta
    , auto const& tau
) noexcept {
        using std::pow;
    return 
          1 
        + 2 * delta * phi_r_d (delta, tau) 
        + pow (delta, 2) * phi_r_dd (delta, tau)
    ;
}

    constexpr auto
d_density_d_temperature_at_pressure_numerator_d_tau (
      auto const& delta
    , auto const& tau
) noexcept {
    return
          delta * phi_r_dt (delta, tau)
        - delta * phi_r_dt (delta, tau)
        - delta * tau * phi_r_dtt (delta, tau)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_denominator_d_tau (
      auto const& delta
    , auto const& tau
) noexcept {
        using std::pow;
    return
          2 * delta * phi_r_dt (delta, tau)
        + pow (delta, 2) * phi_r_ddt (delta, tau)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_numerator_d_delta (
      auto const& delta
    , auto const& tau
) noexcept {
    return
          phi_r_d (delta, tau) 
        + delta * phi_r_dd (delta, tau)
        - delta * tau * phi_r_ddt (delta, tau)
        - tau * phi_r_dt (delta, tau)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_denominator_d_delta (
      auto const& delta
    , auto const& tau
) noexcept {
        using std::pow;
    return
          2 * phi_r_d (delta, tau) 
        + 4 * delta * phi_r_dd (delta, tau) 
        + pow (delta, 2) * phi_r_ddd (delta, tau)
    ;
}


} // namespace detail

#define CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(NAME, FORMULA)  \
    constexpr auto                                       \
NAME##_dt (                                              \
      auto const& density                                \
    , auto const& temperature                            \
) noexcept {                                             \
        using std::pow;                                  \
        auto                                             \
    delta = density / critical_density;                  \
        auto                                             \
    tau = critical_temperature / temperature;            \
    return FORMULA;                                      \
}                                                        \
    constexpr auto                                       \
NAME##_td (                                              \
      auto const& temperature                            \
    , auto const& density                                \
) noexcept {                                             \
    return NAME##_dt (density, temperature);             \
}
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      pressure
    , (1. + delta * detail::phi_r_d (delta, tau)) * density
      * massic_gas_constant * temperature
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_internal_energy
    , tau * (detail::phi_0_t (delta, tau) + detail::phi_r_t (delta, tau))
      * massic_gas_constant * temperature
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_entropy
    , (
            tau * (detail::phi_0_t (delta, tau) + detail::phi_r_t (delta, tau))
          - detail::phi_0 (delta, tau)
          - detail::phi_r (delta, tau)
      ) * massic_gas_constant
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_enthalpy
    , (
            1.
          + tau * (detail::phi_0_t (delta, tau) + detail::phi_r_t (delta, tau))
          + delta * detail::phi_r_d (delta, tau)
      ) * massic_gas_constant * temperature
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_isochoric_heat_capacity
    , -tau * tau
      * (detail::phi_0_tt (delta, tau) + detail::phi_r_tt (delta, tau))
      * massic_gas_constant
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_isobaric_heat_capacity
    , (
            -tau * tau
            * (detail::phi_0_tt (delta, tau) + detail::phi_r_tt (delta, tau))
          + pow (
                  1.
                + delta * detail::phi_r_d (delta, tau)
                - delta * tau * detail::phi_r_dt (delta, tau)
                , 2
            )
            / (
                  1.
                + 2. * delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
            )
      ) * massic_gas_constant
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_gibbs_free_energy
    , (
            1.
          + detail::phi_0 (delta, tau)
          + detail::phi_r (delta, tau)
          + delta * detail::phi_r_d (delta, tau)
      ) * massic_gas_constant * temperature
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      massic_helmholtz_free_energy
    , (detail::phi_0 (delta, tau) + detail::phi_r (delta, tau))
      * massic_gas_constant * temperature
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      speed_of_sound
    , pow (
            (
                  1
                + 2. * delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
                - pow (
                        1.
                      + delta * detail::phi_r_d (delta, tau)
                      - delta * tau * detail::phi_r_dt (delta, tau)
                      , 2
                  )
                  / (
                        tau * tau
                      * (
                              detail::phi_0_tt (delta, tau)
                            + detail::phi_r_tt (delta, tau)
                        )
                  )
            ) * massic_gas_constant * temperature
          , 0.5
      )
)
// AN3, tested against R7
// beta_p
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      isothermal_stress_coefficient
    , (
            1.
          + (
                  delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
            ) / (1. + delta * detail::phi_r_d (delta, tau))
      ) * density
)
// alpha_p
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      relative_pressure_coefficient
    , (
            1.
          - delta * tau * detail::phi_r_dt (delta, tau)
            / (1. + delta * detail::phi_r_d (delta, tau))
      ) / temperature
)
// alpha_v
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      isobaric_cubic_expansion_coefficient
    , (
            1.
          + delta * detail::phi_r_d (delta, tau)
          - delta * tau * detail::phi_r_dt (delta, tau)
      )
      / (
            1.
          + 2 * delta * detail::phi_r_d (delta, tau)
          + delta * delta * detail::phi_r_dd (delta, tau)
      ) / temperature
)
// kappa_t
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      isothermal_compressibility
    , 1.
      / (
            1.
          + 2. * delta * detail::phi_r_d (delta, tau)
          + delta * delta * detail::phi_r_dd (delta, tau)
      ) / density / massic_gas_constant / temperature
)
// Table 3 of R6-95(2018): the Joule-Thomson coefficient (dT/dp)_h, the
// isothermal throttling coefficient (dh/dp)_T, the isentropic
// temperature-pressure coefficient (dT/dp)_s.
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      joule_thomson_coefficient
    , -(
            delta * detail::phi_r_d (delta, tau)
          + delta * delta * detail::phi_r_dd (delta, tau)
          + delta * tau * detail::phi_r_dt (delta, tau)
      )
      / (
            pow (
                  1.
                + delta * detail::phi_r_d (delta, tau)
                - delta * tau * detail::phi_r_dt (delta, tau)
                , 2
            )
          - tau * tau
            * (detail::phi_0_tt (delta, tau) + detail::phi_r_tt (delta, tau))
            * (
                  1.
                + 2. * delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
            )
      ) / density / massic_gas_constant
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      isothermal_throttling_coefficient
    , (
            1.
          - (
                  1.
                + delta * detail::phi_r_d (delta, tau)
                - delta * tau * detail::phi_r_dt (delta, tau)
            )
            / (
                  1.
                + 2. * delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
            )
      ) / density
)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      isentropic_temperature_pressure_coefficient
    , (
            1.
          + delta * detail::phi_r_d (delta, tau)
          - delta * tau * detail::phi_r_dt (delta, tau)
      )
      / (
            pow (
                  1.
                + delta * detail::phi_r_d (delta, tau)
                - delta * tau * detail::phi_r_dt (delta, tau)
                , 2
            )
          - tau * tau
            * (detail::phi_0_tt (delta, tau) + detail::phi_r_tt (delta, tau))
            * (
                  1.
                + 2. * delta * detail::phi_r_d (delta, tau)
                + delta * delta * detail::phi_r_dd (delta, tau)
            )
      ) / density / massic_gas_constant
)

// Derivatives needed for the Born functions (derivatives of the dielectric
// constant)
CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS(
      d_pressure_d_density_at_temperature
    , (
            1
          + 2 * delta * detail::phi_r_d (delta, tau)
          + delta * delta * detail::phi_r_dd (delta, tau)
      ) * massic_gas_constant * temperature
)

#undef CALCULISTO_IAPWS_R6_GENERATE_FUNCTIONS

// kappa_s = (d rho/dp)_s / rho = 1 / (rho w^2)
    constexpr auto
isentropic_compressibility_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        using std::pow;
    return 1. / (density * pow (speed_of_sound_dt (density, temperature), 2));
}
    constexpr auto
isentropic_compressibility_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return isentropic_compressibility_dt (density, temperature);
}

    constexpr auto
d_density_d_temperature_at_pressure_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        auto const
    delta = density / critical_density;
        auto const
    tau = critical_temperature / temperature;
        auto const
    N = detail::d_density_d_temperature_at_pressure_numerator (delta, tau);
        auto const
    D = detail::d_density_d_temperature_at_pressure_denominator (delta, tau);
    return - density / temperature * N / D;
}
    constexpr auto
d_density_d_temperature_at_pressure_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_density_d_temperature_at_pressure_dt (density, temperature);
}
    constexpr auto
d2_density_d_temperature2_at_pressure_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        using std::pow;
        auto const
    delta = density / critical_density;
        auto const
    tau = critical_temperature / temperature;
        auto const
    N = detail::d_density_d_temperature_at_pressure_numerator (delta, tau);
        auto const
    D = detail::d_density_d_temperature_at_pressure_denominator (delta, tau);
        auto const
    E = 
          1
        + 2 * delta * detail::phi_r_d (delta, tau)
        + pow (delta, 2) * detail::phi_r_dd (delta, tau)
        - 2 * delta * tau * detail::phi_r_dt (delta, tau)
        - pow (delta, 2) * tau * detail::phi_r_ddt (delta, tau)
    ;
        auto const
    F =
          2 * detail::phi_r_d (delta, tau)
        + 4 * delta * detail::phi_r_dd (delta, tau)
        + pow (delta, 2) * detail::phi_r_ddd (delta, tau)
    ;
        auto const
    G = delta * pow (tau, 2) * detail::phi_r_dtt (delta, tau);
    return - density / pow (temperature, 2) * (
          G / D
        - 2 * N * E / pow (D, 2)
        + delta * pow (N, 2) * F / pow (D, 3)
    );
}
    constexpr auto
d2_density_d_temperature2_at_pressure_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d2_density_d_temperature2_at_pressure_dt (density, temperature);
}
    constexpr auto
d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        using std::pow;
        auto const
    delta = density / critical_density;
        auto const
    tau = critical_temperature / temperature;
        auto const
    N = detail::d_density_d_temperature_at_pressure_numerator (delta, tau);
        auto const
    D = detail::d_density_d_temperature_at_pressure_denominator (delta, tau);
        auto const
    NT = - detail::d_density_d_temperature_at_pressure_numerator_d_tau (
          delta
        , tau
    ) * tau / temperature;
        auto const
    DT = - detail::d_density_d_temperature_at_pressure_denominator_d_tau (
          delta
        , tau
    ) * tau / temperature;

    return 
          density 
        / pow (temperature, 2)
        * N
        / D
        
        - density 
        / temperature 
        * (NT * D - N * DT)
        / pow (D, 2)
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_d_temperature_at_density_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_density_d_temperature_at_pressure_d_temperature_at_density_dt (
          density
        , temperature
    );
}

    constexpr auto
d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
      auto const& density
    , auto const& temperature
) noexcept {
        using std::pow;
        auto const
    delta = density / critical_density;
        auto const
    tau = critical_temperature / temperature;
        auto const
    N = detail::d_density_d_temperature_at_pressure_numerator (delta, tau);
        auto const
    D = detail::d_density_d_temperature_at_pressure_denominator (delta, tau);
        auto const
    ND = detail::d_density_d_temperature_at_pressure_numerator_d_delta (
          delta
        , tau
    ) / critical_density;
        auto const
    DD = detail::d_density_d_temperature_at_pressure_denominator_d_delta (
          delta
        , tau
    ) / critical_density;
    // return - density / temperature * N / D;
    return 
        (
        - 1 / temperature * N / D
        - density / temperature * (ND * D - N * DD) / pow (D, 2)
        )
    ;
}
    constexpr auto
d_density_d_temperature_at_pressure_d_density_at_temperature_td (
      auto const& temperature
    , auto const& density
) noexcept {
    return d_density_d_temperature_at_pressure_d_density_at_temperature_dt (
          density
        , temperature
    );
}


// The second and third virial coefficients (Table 3 of R6-95(2018)), the
// limits at zero density of (d (p / (rho R T)) / d rho)_T and of
// (d2 (p / (rho R T)) / d rho2)_T / 2: B rho_c = lim phi^r_delta and
// C rho_c^2 = lim phi^r_delta delta. Only the terms with d_i = 1 contribute
// to B, and those with d_i = 2, or d_i = 1 and c_i = 1, to C, with the
// non-analytical terms, where theta = A + 1 - tau.
    namespace
detail
{
    // The terms the limits use, by their numbers in Table 2 (n_2 begins at
    // term 8).
    static_assert (d_1[0] == 1 and d_1[1] == 1 and d_1[2] == 1);
    static_assert (d_1[3] == 2 and d_1[4] == 2);
    // Terms 8 to 10: delta exp (-delta), whose second derivative at zero is
    // -2; term 23: delta exp (-delta^2), whose second derivative is zero.
    static_assert (d_2[8 - 8] == 1 and c_2[8 - 8] == 1);
    static_assert (d_2[9 - 8] == 1 and c_2[9 - 8] == 1);
    static_assert (d_2[10 - 8] == 1 and c_2[10 - 8] == 1);
    static_assert (d_2[23 - 8] == 1 and c_2[23 - 8] == 2);
    static_assert (d_2[11 - 8] == 2 and d_2[12 - 8] == 2);
    static_assert (
           d_2[24 - 8] == 2 and d_2[25 - 8] == 2 and d_2[26 - 8] == 2
    );

    // The parts of the non-analytical terms 55 and 56: lim phi_4_r_d and
    // lim phi_4_r_dd at zero density. They are less than exp (-28) of the
    // others, but tested on their own.
        constexpr auto
    virial_b_non_analytical (auto const& tau) noexcept
    {
            using std::exp, std::pow;
            auto const
        theta = A + 1. - tau;
        return sum (
              n_4
            * pow (theta * theta + B, b)
            * exp (-C - D * pow (tau - 1., 2))
        );
    }
        constexpr auto
    virial_c_non_analytical (auto const& tau) noexcept
    {
            using std::exp, std::pow;
            auto const
        theta = A + 1. - tau;
            auto const
        delta_function = theta * theta + B;
        return 4 * sum (
              n_4
            * exp (-C - D * pow (tau - 1., 2))
            * pow (delta_function, b - 1.)
            * (C * delta_function - b * (A * theta / beta_2 + a * B))
        );
    }
} // namespace detail

    constexpr auto
second_virial_coefficient_t (auto const& temperature) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    tau = critical_temperature / temperature;
        auto const
    polynomial =
          n_1[0] * pow (tau, t_1[0])
        + n_1[1] * pow (tau, t_1[1])
        + n_1[2] * pow (tau, t_1[2])
        + n_2[8 - 8] * pow (tau, t_2[8 - 8])
        + n_2[9 - 8] * pow (tau, t_2[9 - 8])
        + n_2[10 - 8] * pow (tau, t_2[10 - 8])
        + n_2[23 - 8] * pow (tau, t_2[23 - 8])
    ;
    return (polynomial + virial_b_non_analytical (tau)) / critical_density;
}

    constexpr auto
third_virial_coefficient_t (auto const& temperature) noexcept
{
        using std::pow;
        using namespace detail;
        auto const
    tau = critical_temperature / temperature;
        auto const
    polynomial =
          2 * (
              n_1[3] * pow (tau, t_1[3])
            + n_1[4] * pow (tau, t_1[4])
            + n_2[11 - 8] * pow (tau, t_2[11 - 8])
            + n_2[12 - 8] * pow (tau, t_2[12 - 8])
            + n_2[24 - 8] * pow (tau, t_2[24 - 8])
            + n_2[25 - 8] * pow (tau, t_2[25 - 8])
            + n_2[26 - 8] * pow (tau, t_2[26 - 8])
          )
        - 2 * (
              n_2[8 - 8] * pow (tau, t_2[8 - 8])
            + n_2[9 - 8] * pow (tau, t_2[9 - 8])
            + n_2[10 - 8] * pow (tau, t_2[10 - 8])
          )
    ;
    return
          (polynomial + virial_c_non_analytical (tau))
        / critical_density
        / critical_density
    ;
}

} // inline namespace r6_95_2018
} // namespace calculisto::thermodynamics::h2o::iapws::r6
// vim: foldmethod=marker
