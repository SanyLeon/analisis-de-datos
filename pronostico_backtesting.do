*==============================================================
* PRONOSTICO Y BACKTESTING (origen movil, ventana expansiva)
* Modelos: Naive, Naive estacional, Deriva, Holt-Winters
* (aditivo y multiplicativo), Tendencia + dummies estacionales
* Metricas: RMSE, MAE, MAPE, sesgo, MASE y RMSE relativo
*==============================================================
clear all
set more off

*---------------- 0. PARAMETROS -------------------------------
local s      = 12      // periodo estacional: 12 mensual, 4 trimestral
local h      = 12      // horizonte de pronostico
local pct    = 0.70    // proporcion inicial de entrenamiento

*---------------- 1. DATOS ------------------------------------
* Datos SIMULADOS para probar. Reemplace este bloque por los suyos.
set seed 12345
set obs 120
gen fecha = ym(2016,1) + _n - 1
gen double y = 100 + 0.8*_n + 12*sin(2*_pi*_n/12) + rnormal(0,4)

* Ejemplo con datos propios (columnas: anio, mes, ventas):
* import excel "datos.xlsx", firstrow clear
* gen fecha = ym(anio, mes)
* rename ventas y

format fecha %tm          // trimestral: yq(anio,trim) y %tq
sort fecha
tsset fecha

* La serie no debe tener huecos ni valores perdidos
assert !missing(y)
assert fecha - fecha[_n-1] == 1 if _n > 1

keep fecha y
tempfile base acumulado
save `base'

local T  = _N
local R  = max(floor(`pct'*`T'), 3*`s')
assert `R' + `h' <= `T'

* Escala del MASE: error del naive estacional en el entrenamiento inicial
gen double dif = abs(y - y[_n-`s'])
summarize dif in 1/`R', meanonly
local escala = r(mean)
drop dif

tsline y, title("Serie observada") name(serie, replace)

*---------------- 2. PROGRAMA DE PRONOSTICO -------------------
capture program drop pronosticar
program define pronosticar
    args origen h s

    keep if fecha <= `origen'
    local n = _N
    tsappend, add(`h')
    gen estacion = mod(fecha, `s') + 1

    * Naive: repite el ultimo valor
    gen double f_naive = y[`n'] if _n > `n'

    * Naive estacional: repite la misma estacion del ultimo ciclo
    gen double f_snaive = y[`n' - `s' + 1 + mod(_n - `n' - 1, `s')] if _n > `n'

    * Deriva: ultimo valor mas el cambio promedio historico
    gen double f_deriva = y[`n'] + (_n - `n')*(y[`n'] - y[1])/(`n' - 1) if _n > `n'

    * Holt-Winters aditivo
    capture tssmooth shwinters double f_hwadit = y if fecha <= `origen', ///
        additive period(`s') forecast(`h')
    if _rc gen double f_hwadit = .

    * Holt-Winters multiplicativo (requiere y > 0)
    capture tssmooth shwinters double f_hwmult = y if fecha <= `origen', ///
        period(`s') forecast(`h')
    if _rc gen double f_hwmult = .

    * Tendencia lineal + dummies estacionales
    quietly regress y c.fecha i.estacion if fecha <= `origen'
    predict double f_tendlin, xb

    * Tendencia cuadratica + dummies estacionales
    quietly regress y c.fecha##c.fecha i.estacion if fecha <= `origen'
    predict double f_tendcuad, xb

    * Log-lineal + dummies (con correccion del sesgo al volver a niveles)
    gen double lny = ln(y)
    capture quietly regress lny c.fecha i.estacion if fecha <= `origen'
    if _rc gen double f_loglin = .
    else {
        predict double xb_log, xb
        gen double f_loglin = exp(xb_log + e(rmse)^2/2)
    }
end

*---------------- 3. BACKTESTING ------------------------------
local primero = 1
local ultimo  = `T' - `h'

forvalues i = `R'/`ultimo' {
    use `base', clear
    tsset fecha
    local origen = fecha[`i']

    quietly {
        pronosticar `origen' `h' `s'
        keep if fecha > `origen'
        gen origen = `origen'
        gen horizonte = fecha - `origen'
        keep origen fecha horizonte f_*

        * Recuperar el valor observado
        merge 1:1 fecha using `base', keep(match) nogenerate

        if !`primero' append using `acumulado'
        save `acumulado', replace
    }
    local primero = 0
}

*---------------- 4. METRICAS DE ERROR ------------------------
use `acumulado', clear
format origen fecha %tm
reshape long f_, i(origen fecha horizonte) j(modelo) string
rename f_ pronostico
drop if missing(pronostico)

gen double error = y - pronostico
gen double e2    = error^2
gen double ae    = abs(error)
gen double ape   = 100*abs(error/y) if y != 0

tempfile errores
save `errores'

* 4.1 Ranking global
collapse (mean) mse=e2 mae=ae mape=ape sesgo=error (count) n=error, by(modelo)
gen double rmse = sqrt(mse)
gen double mase = mae/`escala'
summarize rmse if modelo == "snaive", meanonly
gen double rmse_rel = rmse/r(mean)     // < 1 supera al naive estacional
drop mse
sort rmse
order modelo rmse mae mape mase rmse_rel sesgo n
format rmse mae mape mase rmse_rel sesgo %9.3f

di _n "RANKING DE MODELOS (fuera de muestra)"
list, noobs separator(0)
export excel using "metricas_backtesting.xlsx", firstrow(variables) replace

local mejor = modelo[1]
di _n "Mejor modelo segun RMSE: `mejor'"

* 4.2 RMSE por horizonte
use `errores', clear
collapse (mean) mse=e2, by(modelo horizonte)
gen double rmse = sqrt(mse)
drop mse
reshape wide rmse, i(horizonte) j(modelo) string
list, noobs separator(0)

twoway line rmse* horizonte, title("RMSE por horizonte") ///
    ytitle("RMSE") xtitle("Horizonte") name(rmse_h, replace)

*---------------- 5. PRONOSTICO FINAL -------------------------
use `base', clear
tsset fecha
local fin = fecha[_N]
quietly pronosticar `fin' `h' `s'
gen double pronostico = f_`mejor' if fecha > `fin'
format fecha %tm

list fecha pronostico if fecha > `fin', noobs
tsline y pronostico, title("Pronostico con modelo: `mejor'") ///
    legend(order(1 "Observado" 2 "Pronostico")) name(final, replace)

keep fecha y pronostico
export excel using "pronostico_final.xlsx", firstrow(variables) replace


*

sum
reg 

twoway scatter
