import streamlit as st
import pandas as pd
import numpy as np
import math

# =====================================================================
# 🛠️ FUNCIONES MATEMÁTICAS - MÉTODO 1 (Slattery-Bird, 1958)
# =====================================================================

def calcular_difusividad_slattery_bird_estricto(T, P_bar, M_A, M_B, Tc_A, Tc_B, Pc_bar_A, Pc_bar_B):
    """
    Calcula el coeficiente de difusividad binaria D_AB usando literalmente
    las ecuaciones 4 a 8 del paper original de Slattery & Bird (1958), 
    ideal para coincidir paso a paso con hojas de cálculo de Excel.
    """
    # 1. Conversión de presión del sistema e individuales a atmósferas
    P_atm = P_bar / 1.01325
    Pc_atm_A = Pc_bar_A / 1.01325
    Pc_atm_B = Pc_bar_B / 1.01325
    
    # 2. Reglas de mezclado del paper (Ecuaciones 6, 7 y 8)
    M_AB = (2.0 * M_A * M_B) / (M_A + M_B)
    Tc_AB = math.sqrt(Tc_A * Tc_B)
    Pc_AB = math.sqrt(Pc_atm_A * Pc_atm_B)
    
    # 3. Ecuación 4: Cálculo del factor (p D_AB)_R
    # (p D_AB)_R = 3.882e-4 * (T / Tc_AB)**1.823
    termino_R = 3.882e-4 * (T / Tc_AB)**1.823
    
    # 4. Ecuación 5: Despeje de D_AB
    # (p D_AB)_R = p * D_AB * (M_AB)**(1/2) * (Pc_AB)**(-2/3) * (Tc_AB)**(-5/6)
    
    numerador = termino_R * (Pc_AB**(2.0/3.0)) * (Tc_AB**(5.0/6.0))
    denominador = P_atm * math.sqrt(M_AB)
    
    D_AB = numerador / denominador
    
    # Devolvemos las variables intermedias para que las compares con tus columnas de Excel
    return D_AB, M_AB, Tc_AB, Pc_AB, termino_R


# =====================================================================
# 🛠️ FUNCIONES MATEMÁTICAS - MÉTODO 2 (Hirschfelder-Bird-Spotz)
# =====================================================================

# =====================================================================
# 🛠️ FUNCIONES MATEMÁTICAS - MÉTODO 2 (Chen y Othmer, 1962)
# =====================================================================

def calcular_difusividad_chen_othmer(T, P_bar, M_A, M_B, T_cA, T_cB, V_cA, V_cB):
    """
    Calcula D_AB usando la correlación de Chen y Othmer (1962).
    """
    # Presión convertida a atmósferas
    P_atm = P_bar / 1.01325 
    
    # 1. Numerador
    numerador = 0.43 * ((T / 100.0)**1.81) * math.sqrt((1.0 / M_A) + (1.0 / M_B))
    
    # 2. Términos del denominador para visualización en tabla
    term_Tc = ((T_cA * T_cB) / 10000.0)**0.1405
    term_Vc = ((V_cA / 100.0)**0.4 + (V_cB / 100.0)**0.4)**2
    
    # Denominador completo
    denominador = P_atm * term_Tc * term_Vc
    
    # 3. Resultado final D_AB
    D_AB = numerador / denominador
    
    return D_AB, term_Tc, term_Vc, numerador, denominador


# =====================================================================
# CONFIGURACIÓN DE LA PÁGINA (UI)
# =====================================================================
st.set_page_config(page_title="Simulador de Difusividad Másica", layout="wide")
st.title("🧪 Simulador de Coeficientes de Difusividad Másica")

# --- NAVEGACIÓN LATERAL ---
st.sidebar.title("Navegación")
seccion = st.sidebar.radio("Selecciona la Mezcla:", ["💨 Coke Oven Gas", "💧 SoyBean Oil"])
st.sidebar.markdown("---")

st.sidebar.header("⚙️ Condiciones del Sistema")
T = st.sidebar.number_input("Temperatura (K)", min_value=1.0, max_value=2000.0, value=298.15, step=5.0)
P = st.sidebar.number_input("Presión (bar)", min_value=0.01, max_value=500.0, value=1.013, step=0.1)


# =====================================================================
# 🟢 SECCIÓN 1: GASES (Coke Oven Gas)
# =====================================================================
if seccion == "💨 Coke Oven Gas":
    st.info("📌 Sistema Multicomponente: Coke Oven Gas")

    # ==========================================
    # 1. BASE DE DATOS DE COMPONENTES 
    # ==========================================
    datos_componentes = {
        'Componente': ['H2', 'CH4', 'CO', 'CO2', 'N2', 'C2H4', 'C2H6', 'C3H6', 'H2S'],
        'M (g/mol)': [2.016, 16.043, 28.01, 44.009, 28.014, 28.054, 30.07, 42.08, 34.081],
        'y_i': [0.55, 0.25, 0.06, 0.03, 0.04, 0.02, 0.015, 0.005, 0.03],
        'T_c (K)': [33.145, 190.564, 132.86, 304.1282, 126.192, 282.35, 305.322, 364.211, 373.1],
        'P_c (bar)': [13.68, 45.99, 34.99, 73.83, 34.0, 50.4, 48.72, 46.65, 89.63],
        'V_c (cm3/mol)': [64.2, 98.6, 93.1, 94.0, 89.2, 131.0, 145.5, 181.0, 97.7] # Volúmenes críticos V_c
    }
    df_comp = pd.DataFrame(datos_componentes)
    componentes = df_comp['Componente'].tolist()

    # ==========================================
    # 2. PESTAÑAS (TABS) DE TRABAJO
    # ==========================================
    tab1, tab2, tab3 = st.tabs(["📊 Método 1: Slattery-Bird", "📈 Método 2: Chen-Othmer", "🧩 Regla de Mezclado"])    

    # --- PESTAÑA MÉTODO 1 (Slattery-Bird) ---
    with tab1:
        st.subheader("Cálculo de Difusividad Binaria ($D_{AB}$) - Método de Slattery-Bird (1958)")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K` | Presión = `{P} bar`")
        st.markdown("---")
        
        # ---> INICIO DE LA SECCIÓN DE FÓRMULAS <---
        with st.expander("📖 Ver fórmulas del Método de Slattery & Bird (1958)"):
            st.markdown("**1. Parámetros de interacción binaria (Ecs. 6, 7 y 8):**")
            st.latex(r"M_{AB} = \frac{2 M_A M_B}{M_A + M_B} \quad \text{(Ec. 6)}")
            st.latex(r"T_{cAB} = \sqrt{T_{cA} T_{cB}} \quad \text{(Ec. 7)}")
            st.latex(r"p_{cAB} = \sqrt{p_{cA} p_{cB}} \quad \text{(Ec. 8)}")
            
            st.markdown("**2. Factor reducido de difusividad (Ec. 4):**")
            st.latex(r"(p \mathscr{D}_{AB})_R = 3.882 \times 10^{-4} \left( \frac{T}{T_{cAB}} \right)^{1.823} \quad \text{(Ec. 4)}")
            
            st.markdown("**3. Despeje de la Difusividad Binaria Real (Ec. 5):**")
            st.latex(r"(p \mathscr{D}_{AB})_R = \frac{p \mathscr{D}_{AB}}{\left( p_{cAB} \right)^{2/3} \left( T_{cAB} \right)^{5/6} \left( \frac{1}{M_{AB}} \right)^{1/2}} \quad \text{(Ec. 5)}")
            st.markdown("*Nota: En el código, la Ec. 5 se despeja matemáticamente para hallar $\mathscr{D}_{AB}$.*")
        # ---> FIN DE LA SECCIÓN DE FÓRMULAS <---

        for comp_base in componentes:
            datos_A = df_comp[df_comp['Componente'] == comp_base].iloc[0]
            M_A = datos_A['M (g/mol)']
            Tc_A = datos_A['T_c (K)']
            Pc_A = datos_A['P_c (bar)']
            
            resultados_comp = []
            
            for comp_B in componentes:
                if comp_base == comp_B:
                    continue 
                    
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B = datos_B['M (g/mol)']
                Tc_B = datos_B['T_c (K)']
                Pc_B = datos_B['P_c (bar)']
                
                # Ejecutar la función estructurada exactamente como en el paper
                D_AB, M_AB, Tc_AB, Pc_AB, termino_R = calcular_difusividad_slattery_bird_estricto(
                    T, P, M_A, M_B, Tc_A, Tc_B, Pc_A, Pc_B
                )
                
                # Agregamos las columnas intermedias para validar con tu hoja de cálculo
                resultados_comp.append({
                    'Gas (B)': comp_B,
                    'M_AB (Ec.6)': round(M_AB, 4),
                    'T_cAB [K] (Ec.7)': round(Tc_AB, 4),
                    'P_cAB [atm] (Ec.8)': round(Pc_AB, 4),
                    '(p D_AB)_R (Ec.4)': round(termino_R, 6),
                    '🧪 D_AB (cm²/s)': round(D_AB, 6)
                })
            
            st.markdown(f"#### 🔵 Interacciones para **{comp_base}**")
            df_resultados_comp = pd.DataFrame(resultados_comp)
            st.dataframe(df_resultados_comp, use_container_width=True, hide_index=True)

    # --- PESTAÑA MÉTODO 2 (Chen y Othmer) ---
    with tab2:
        st.subheader("Cálculo de Difusividad Binaria ($D_{AB}$) - Método Chen y Othmer (1962)")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K` | Presión = `{P} bar`")
        
        with st.expander("📖 Ver fórmula de Chen y Othmer"):
            st.latex(r"""
            D_{AB} = \frac{0.43 \left(\frac{T}{100}\right)^{1.81} \left(\frac{1}{M_A}+\frac{1}{M_B}\right)^{1/2}}{P\,\left(\frac{T_{cA}T_{cB}}{10^4}\right)^{0.1405} \left[ \left(\frac{V_{cA}}{100}\right)^{0.4} + \left(\frac{V_{cB}}{100}\right)^{0.4} \right]^2}
            """)
            st.markdown("*Donde $P$ se opera en atmósferas, $T$ y $T_c$ en K, y $V_c$ en $cm^3/mol$.*")
            
        st.markdown("---")
        
        for comp_base in componentes:
            datos_A = df_comp[df_comp['Componente'] == comp_base].iloc[0]
            M_A = datos_A['M (g/mol)']
            T_cA = datos_A['T_c (K)']
            V_cA = datos_A['V_c (cm3/mol)']
            
            resultados_comp = []
            
            for comp_B in componentes:
                if comp_base == comp_B:
                    continue 
                    
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B = datos_B['M (g/mol)']
                T_cB = datos_B['T_c (K)']
                V_cB = datos_B['V_c (cm3/mol)']
                
                # Ejecutar el cálculo
                D_AB, term_Tc, term_Vc, numerador, denominador = calcular_difusividad_chen_othmer(
                    T, P, M_A, M_B, T_cA, T_cB, V_cA, V_cB
                )
                
                # Guardar resultados con columnas intermedias para que compares con tu Excel
                resultados_comp.append({
                    'Gas (B)': comp_B,
                    'Término T_c': round(term_Tc, 4),
                    'Término V_c': round(term_Vc, 4),
                    'Numerador': round(numerador, 4),
                    'Denominador': round(denominador, 4),
                    '🧪 D_AB (cm²/s)': round(D_AB, 6)
                })
            
            st.markdown(f"#### 🟠 Interacciones para **{comp_base}**")
            df_resultados_comp = pd.DataFrame(resultados_comp)
            st.dataframe(df_resultados_comp, use_container_width=True, hide_index=True)

    # --- PESTAÑA REGLA DE MEZCLADO ---
    with tab3:
        st.subheader("Regla de Mezclado Multicomponente")
        st.info("A la espera para definir la difusividad efectiva.")

# =====================================================================
# 🔵 SECCIÓN 2: LÍQUIDOS (SoyBean Oil)
# =====================================================================
elif seccion == "💧 SoyBean Oil":
    st.info("📌 Sección reservada para el cálculo en fase líquida.")