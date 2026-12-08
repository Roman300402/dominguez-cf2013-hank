// ========================================================================
// Archivo: cf2013_rank_val.mod
// Parte 1(b) - Validacion RANK en Dynare (orden 1) vs. Helix
// Calibracion: Medias posteriores de la Etapa B para Mexico (1993:Q2-2019:Q4)
// ========================================================================

@#include "cf2013_model.inc"

// Sobrescribir con las medias posteriores exactas de la Etapa B (Tabla 9)
phi   = 14.7406;
theta = 0.8400;
eta   = 0.7866;
rho_a = 0.8850;
rho_g = 0.7146;
rho_R = 0.7885;

// Desviaciones estandar posteriores de los tres choques (Tabla 9)
shocks;
    var e_a; stderr 0.0047;
    var e_g; stderr 0.0015;
    var e_R; stderr 0.0025;
end;

steady;
check;

// Solucion a primer orden (irf = 40 trimestres)
stoch_simul(order=1, irf=40, nograph, nocorr, nomoments);

// ------------------------------------------------------------------------
// Exportar estado estacionario e IRFs (desviaciones en nivel) a CSV
// Compatible con MATLAB y GNU Octave
// ------------------------------------------------------------------------
verbatim;
    var_list = {'y','c','i','h','k','d','tb','w','u','q','R','S','a','g','R_star','lambda'};
    shock_list = {'e_a','e_g','e_R'};

    % 1. Estado estacionario
    fid = fopen('dynare_ss.csv', 'w');
    fprintf(fid, 'variable,steady_state\n');
    for j = 1:length(var_list)
        vname = var_list{j};
        idx = find(strcmp(cellstr(M_.endo_names), vname));
        fprintf(fid, '%s,%.12f\n', vname, oo_.steady_state(idx));
    end
    fclose(fid);

    % 2. IRFs por choque (desviaciones en nivel respecto al EE, t = 1..40)
    for s = 1:length(shock_list)
        sname = shock_list{s};
        fname = sprintf('dynare_irf_%s.csv', sname);
        fid = fopen(fname, 'w');
        fprintf(fid, 't');
        for j = 1:length(var_list)
            fprintf(fid, ',%s', var_list{j});
        end
        fprintf(fid, '\n');

        T_irf = options_.irf;
        for t = 1:T_irf
            fprintf(fid, '%d', t);
            for j = 1:length(var_list)
                field = sprintf('%s_%s', var_list{j}, sname);
                if isfield(oo_.irfs, field)
                    val = oo_.irfs.(field)(t);
                else
                    val = 0.0;
                end
                fprintf(fid, ',%.12e', val);
            end
            fprintf(fid, '\n');
        end
        fclose(fid);
    end
    disp('Exportacion completada: dynare_ss.csv, dynare_irf_e_a.csv, dynare_irf_e_g.csv, dynare_irf_e_R.csv');
end;
