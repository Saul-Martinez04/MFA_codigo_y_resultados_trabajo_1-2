#!/usr/bin/env python3
"""Referencia para el choque adherido débil de un cono aislado.

Ecuación de Taylor–Maccoll y condición de tangencia según Slater (2024),
NASA/TM-20240008586, §7.2. https://ntrs.nasa.gov/citations/20240008586
Los ángulos y las posiciones calculadas no proceden de OpenFOAM.
"""

from math import asin, atan, cos, degrees, isfinite, radians, sin, sqrt, tan


GAMMA = 1.4
SEMIANGULO_CONO = atan(18.0 / 72.0)
VERTICE_X_MM = -30.0
RADIO_MM = 24.0
PASO_RAD = 0.00005


def derivada_polar(angulo, radial, polar):
    """Devuelve d(V_theta/V_max)/d(theta), con los ángulos en radianes."""
    sonido_cuadrado = (GAMMA - 1) / 2 * (1 - radial**2 - polar**2)
    polar_cuadrado = polar**2
    return (
        radial * polar_cuadrado
        - sonido_cuadrado * (2 * radial + polar / tan(angulo))
    ) / (sonido_cuadrado - polar_cuadrado)


def angulo_de_tangencia(mach, beta):
    """Integra desde el choque hasta V_theta=0 mediante Runge–Kutta de orden 4."""
    velocidad = mach / sqrt(2 / (GAMMA - 1) + mach**2)
    mach_normal_cuadrado = (mach * sin(beta)) ** 2
    salto_densidad = (GAMMA + 1) * mach_normal_cuadrado / (
        (GAMMA - 1) * mach_normal_cuadrado + 2
    )
    radial = velocidad * cos(beta)
    polar = -velocidad * sin(beta) / salto_densidad
    angulo = beta
    paso = -PASO_RAD

    while angulo > 0.005:
        radial_1 = polar
        polar_1 = derivada_polar(angulo, radial, polar)

        radial_2 = polar + paso * polar_1 / 2
        polar_2 = derivada_polar(
            angulo + paso / 2, radial + paso * radial_1 / 2, radial_2
        )

        radial_3 = polar + paso * polar_2 / 2
        polar_3 = derivada_polar(
            angulo + paso / 2, radial + paso * radial_2 / 2, radial_3
        )

        radial_4 = polar + paso * polar_3
        polar_4 = derivada_polar(angulo + paso, radial + paso * radial_3, radial_4)

        radial += paso / 6 * (radial_1 + 2 * radial_2 + 2 * radial_3 + radial_4)
        nuevo_polar = polar + paso / 6 * (polar_1 + 2 * polar_2 + 2 * polar_3 + polar_4)
        if not isfinite(nuevo_polar):
            break
        if nuevo_polar >= 0:
            return angulo + paso * (-polar) / (nuevo_polar - polar)

        polar = nuevo_polar
        angulo += paso

    raise ValueError(f"La integración no alcanzó la tangencia con beta={degrees(beta):.4f}°")


def angulo_de_choque(mach):
    """Busca el primer cambio de signo, correspondiente a la rama débil."""
    comienzo = asin(1 / mach) + 0.0001
    extremo = radians(89.999)
    inferior = comienzo
    error_inferior = angulo_de_tangencia(mach, inferior) - SEMIANGULO_CONO

    for indice in range(1, 200):
        superior = comienzo + (extremo - comienzo) * indice / 200
        error_superior = angulo_de_tangencia(mach, superior) - SEMIANGULO_CONO
        if error_superior == 0:
            return superior
        if error_inferior * error_superior < 0:
            break
        inferior, error_inferior = superior, error_superior
    else:
        raise ValueError(f"No se encontró una rama adherida para M={mach:.2f}")

    for _ in range(25):
        medio = (inferior + superior) / 2
        error_medio = angulo_de_tangencia(mach, medio) - SEMIANGULO_CONO
        if error_medio == 0:
            return medio
        if error_inferior * error_medio > 0:
            inferior, error_inferior = medio, error_medio
        else:
            superior = medio

    return (inferior + superior) / 2


def main():
    print(f"M_inf  beta [grados]  x [mm] para r={RADIO_MM:g} mm")
    for mach in (1.25, 1.50, 1.60):
        beta = angulo_de_choque(mach)
        posicion_x = VERTICE_X_MM + RADIO_MM / tan(beta)
        print(f"{mach:5.2f}  {degrees(beta):13.6f}  {posicion_x:20.6f}")


if __name__ == "__main__":
    main()
