// ========================================================================
// Archivo: cf2013_model.inc
// Etapa B - Parte 1: Encompassing Model (Chang & Fernandez, 2013)
// ========================================================================

var y c i h k d w u lambda q R S tb a g R_star;
varexo e_a e_g e_R;

parameters sigma omega alpha tau psi delta R_star_ss S_ss d_y_ratio theta
           eta phi mu rho_a rho_g rho_R a_ss;

// ------------------------------------------------------------------------
// 1. Calibracion y valores iniciales (Tablas 1 y 3 de C&F, 2013)
// ------------------------------------------------------------------------
sigma     = 2.000;
omega     = 1.625;
alpha     = 0.6868;
R_star_ss = 1.0025;
tau       = 1.7168;
psi       = 0.001;
S_ss      = 1.0120;
delta     = 0.050;
d_y_ratio = 0.100;
a_ss      = 1.000;

// Parametros estimados (inicializados en la moda posterior del Encompassing Model)
theta     = 0.69;
eta       = 0.73;
phi       = 14.76;
mu        = 1.0063;
rho_a     = 0.89;
rho_g     = 0.72;
rho_R     = 0.81;

// ------------------------------------------------------------------------
// BLOQUE DEL MODELO ESTRUCTURAL (Ecuaciones A-1 a A-16 de la Etapa A)
// ------------------------------------------------------------------------
model;
    // Operadores locales analiticos (compatibles con Dynare 7.2 y MCMC)
    #beta_eff = (mu^sigma) / (R_star_ss * S_ss);
    #R_ss_loc = R_star_ss * S_ss;
    #u_ss_loc = R_ss_loc - 1 + delta;
    #keff_loc = ( (1 - alpha) / u_ss_loc )^(1 / alpha);
    #w_ss_loc = ( alpha * keff_loc^(1 - alpha) * mu ) / ( 1 + theta * (R_ss_loc - 1) );
    #h_ss_loc = ( w_ss_loc / (tau * omega) )^(1 / (omega - 1));
    #k_ss_loc = keff_loc * mu * h_ss_loc;
    #y_ss_loc = (k_ss_loc^(1 - alpha)) * ((mu * h_ss_loc)^alpha);
    #d_bar    = d_y_ratio * y_ss_loc;

    [name = 'A-1 Frontera de Produccion']
    y = a * k(-1)^(1-alpha) * (g * h)^alpha;

    [name = 'A-2 Ley de movimiento de acumulacion de capital']
    k * g = (1-delta)*k(-1) + i - (phi/2) * k(-1) * ( (k * g / k(-1)) - mu )^2;

    [name = 'A-3 Demanda de trabajo sujeta a restriccion de liquidez']
    w * ( 1 + theta * ( R(-1) - 1 ) ) = a * alpha * k(-1)^(1-alpha) * g^alpha * h^(alpha - 1);

    [name = 'A-4 Demanda corporativa de capital']
    u = a * (1-alpha) * k(-1)^(-alpha) * (g * h)^alpha;

    [name = 'A-5 Utilidad marginal del consumo (GHH)']
    lambda = ( c - tau * h^omega )^(-sigma);

    [name = 'A-6 Oferta de trabajo intratemporal']
    w = tau * omega * h^(omega - 1);

    [name = 'A-7 Ecuacion de Euler para la tenencia de bonos soberanos']
    lambda * q = beta_eff * g^(-sigma) * lambda(+1);

    [name = 'A-8 Ecuacion de Euler para la formacion de capital fisico']
    1 + phi * ( (k * g / k(-1)) - mu ) = beta_eff * g^(-sigma) * (lambda(+1) / lambda) * ( u(+1) + 1 - delta - ( (phi/2) * ( (k(+1) * g(+1) / k) - mu )^2 - phi * ( (k(+1) * g(+1) / k) ) * ( (k(+1) * g(+1) / k) - mu ) ) );

    [name = 'A-9 Restriccion macroeconomica de recursos']
    y + q * d * g = c + i + d(-1);

    [name = 'A-10 Identidad contable de la Balanza Comercial']
    tb = y - c - i;

    [name = 'A-11 Mecanismo de cierre: prima elastica al nivel de deuda']
    1/q = R + psi * ( exp( d - d_bar ) - 1 );

    [name = 'A-12 Identidad de la tasa de interes interna']
    R = S * R_star;

    [name = 'A-13 Dinamica del spread soberano endogeno']
    log(S / S_ss) = -eta * ( log( a(+1) * g(+1)^alpha ) - log( mu^alpha ) );

    [name = 'A-14 Componente AR(1): Productividad transitoria']
    log(a) = rho_a * log(a(-1)) + e_a;

    [name = 'A-15 Componente AR(1): Crecimiento tendencial']
    log(g / mu) = rho_g * log(g(-1) / mu) + e_g;

    [name = 'A-16 Componente AR(1): Tasa de interes internacional']
    log(R_star / R_star_ss) = rho_R * log(R_star(-1) / R_star_ss) + e_R;
end;

// ------------------------------------------------------------------------
// BLOQUE DE ESTADO ESTACIONARIO
// ------------------------------------------------------------------------
steady_state_model;
    g      = mu;
    a      = a_ss;
    R_star = R_star_ss;
    S      = S_ss;
    R      = R_star * S;
    q      = 1 / R;
    u      = R - 1 + delta;
    k_eff  = ( (1 - alpha) / u )^(1 / alpha);
    MPL    = alpha * k_eff^(1 - alpha) * mu;
    w      = MPL / ( 1 + theta * (R - 1) );
    h      = ( w / (tau * omega) )^(1 / (omega - 1));
    k      = k_eff * mu * h;
    y      = k^(1 - alpha) * (mu * h)^alpha;
    d      = d_y_ratio * y;
    i      = k * ( mu - 1 + delta );
    c      = y - i + d * ( q * mu - 1 );
    tb     = y - c - i;
    lambda = ( c - tau * h^omega )^(-sigma);
end;
