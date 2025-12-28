# ======================================================================
# IMPORTATION DES BIBLIOTHÈQUES SCIENTIFIQUES
# ======================================================================

import numpy as np
# NumPy est utilisé pour :
# - le calcul vectoriel (tableaux de fractions molaires)
# - les fonctions mathématiques (logarithme, exponentielle)
# - l’écriture compacte des équations UNIQUAC

import matplotlib.pyplot as plt
# Matplotlib permet de représenter graphiquement :
# - les coefficients d’activité γ
# - l’énergie de Gibbs excédentaire

from scipy.integrate import simpson
# La méthode de Simpson permet une intégration numérique précise
# Elle sera utilisée pour vérifier la relation thermodynamique de Gibbs–Duhem


# ======================================================================
# DÉFINITION DE LA FONCTION UNIQUAC (MÉLANGE BINAIRE)
# ======================================================================
def uniquac_binary(x1, T, r1, r2, q1, q2, a12, a21):
    """
    Cette fonction calcule les coefficients d’activité γ₁ et γ₂
    d’un mélange binaire à l’aide du modèle UNIQUAC.

    Le modèle UNIQUAC (UNIversal QUAsi Chemical) sépare :
    - une contribution combinatorielle (effets de taille et de forme)
    - une contribution résiduelle (interactions énergétiques)

    PARAMÈTRES
    ----------
    x1 : float ou ndarray
        Fraction molaire du constituant 1
    T : float
        Température absolue (Kelvin)
    r1, r2 : float
        Paramètres de volume moléculaire (structure)
    q1, q2 : float
        Paramètres de surface moléculaire
    a12, a21 : float
        Paramètres énergétiques d’interaction (en Kelvin)

    RETOUR
    ------
    gamma1, gamma2 : float ou ndarray
        Coefficients d’activité des constituants 1 et 2
    """

    # ==================================================================
    # CONSTANTES DU MODÈLE UNIQUAC
    # ==================================================================

    R = 8.314
    # Constante universelle des gaz parfaits (J·mol⁻¹·K⁻¹)
    # Elle apparaît dans la formulation théorique complète du modèle

    z = 10
    # Nombre de coordination
    # Il représente le nombre moyen de molécules voisines
    # Valeur standard recommandée par Abrams & Prausnitz (1975)

    # ==================================================================
    # FRACTIONS MOLAIRES
    # ==================================================================

    # Dans un mélange binaire :
    # x1 + x2 = 1
    x2 = 1 - x1

    # ==================================================================
    # FRACTIONS DE VOLUME φ (PHI)
    # ==================================================================
    # Les fractions de volume tiennent compte :
    # - de la taille moléculaire
    # - de la contribution volumique réelle de chaque espèce
    #
    # φ_i = (x_i r_i) / Σ (x_j r_j)

    phi1 = x1 * r1 / (x1 * r1 + x2 * r2)
    phi2 = x2 * r2 / (x1 * r1 + x2 * r2)

    # ==================================================================
    # FRACTIONS DE SURFACE θ (THETA)
    # ==================================================================
    # Les fractions de surface représentent :
    # - la surface de contact disponible
    # - la probabilité de contact entre molécules
    #
    # θ_i = (x_i q_i) / Σ (x_j q_j)

    theta1 = x1 * q1 / (x1 * q1 + x2 * q2)
    theta2 = x2 * q2 / (x1 * q1 + x2 * q2)

    # ==================================================================
    # PARAMÈTRES l_i (CORRECTION DE FORME)
    # ==================================================================
    # Ces paramètres corrigent les effets de forme moléculaire
    # Ils apparaissent uniquement dans la partie combinatorielle

    l1 = (z / 2) * (r1 - q1) - (r1 - 1)
    l2 = (z / 2) * (r2 - q2) - (r2 - 1)

    # ==================================================================
    # CONTRIBUTION COMBINATORIELLE
    # ==================================================================
    # Cette partie dépend UNIQUEMENT :
    # - de la taille des molécules
    # - de leur géométrie
    #
    # Elle serait suffisante pour un mélange athermique

    ln_gamma1_comb = (
        np.log(phi1 / x1)
        # Effet entropique lié à la différence de taille

        + (z / 2) * q1 * np.log(theta1 / phi1)
        # Correction liée à la surface de contact

        + l1
        # Terme de correction géométrique

        - (phi1 / x1) * (x1 * l1 + x2 * l2)
        # Terme de normalisation
    )

    ln_gamma2_comb = (
        np.log(phi2 / x2)
        + (z / 2) * q2 * np.log(theta2 / phi2)
        + l2
        - (phi2 / x2) * (x1 * l1 + x2 * l2)
    )

    # ==================================================================
    # PARAMÈTRES τ (TAU) – INTERACTIONS ÉNERGÉTIQUES
    # ==================================================================
    # τ_ij = exp( - a_ij / T )
    #
    # Ils traduisent la différence d’énergie entre :
    # - une interaction i–j
    # - une interaction i–i

    tau12 = np.exp(-a12 / T)
    tau21 = np.exp(-a21 / T)

    # ==================================================================
    # CONTRIBUTION RÉSIDUELLE
    # ==================================================================
    # Cette part
