import streamlit as st
import pandas as pd
import numpy as np
import math

# =====================================================================
# 🛠️ FUNCIONES MATEMÁTICAS - MÉTODO 1 (Slattery-Bird, 1958)
# =====================================================================

def calcular_difusividad_slattery_bird_estricto(T, P_bar, M_A, M_B, Tc_A, Tc_B, Pc_bar_A, Pc_bar_B, es_polar=False):
    """
    Calcula el coeficiente de difusividad binaria D_AB usando literalmente
    las ecuaciones 4 a 8 del paper original de Slattery & Bird (1958).
    Aplica corrección para moléculas polares (Ec. 9).
    """
    # 1. Conversión de presión del sistema e individuales a atmósferas
    P_atm = P_bar / 1.01325
    Pc_atm_A = Pc_bar_A / 1.01325
    Pc_atm_B = Pc_bar_B / 1.01325
    
    # 2. Reglas de mezclado del paper (Ecuaciones 6, 7 y 8)
    M_AB = (2.0 * M_A * M_B) / (M_A + M_B)
    Tc_AB = math.sqrt(Tc_A * Tc_B)
    Pc_AB = math.sqrt(Pc_atm_A * Pc_atm_B)
    
    # 3. Cálculo del factor (p D_AB)_R dependiendo de la polaridad
    if es_polar:
        # Ecuación 9: Para mezclas con componentes polares 
        termino_R = 5.148e-4 * (T / Tc_AB)**2.334
    else:
        # Ecuación 4: Para mezclas no polares
        termino_R = 3.882e-4 * (T / Tc_AB)**1.823
    
    # 4. Ecuación 5: Despeje de D_AB
    numerador = termino_R * (Pc_AB**(2.0/3.0)) * (Tc_AB**(5.0/6.0))
    denominador = P_atm * math.sqrt(M_AB)
    
    D_AB = numerador / denominador
    
    # Devolvemos las variables intermedias
    return D_AB, M_AB, Tc_AB, Pc_AB, termino_R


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
            
            st.markdown("**2. Factor reducido de difusividad (según polaridad):**")
            st.markdown("*Para mezclas no polares (Ec. 4):*")
            st.latex(r"(p \mathscr{D}_{AB})_R = 3.882 \times 10^{-4} \left( \frac{T}{T_{cAB}} \right)^{1.823}")
            st.markdown("*Para mezclas con componentes polares (Ec. 9):*")
            st.latex(r"(p \mathscr{D}_{AB})_R = 5.148 \times 10^{-4} \left( \frac{T}{T_{cAB}} \right)^{2.334}")
            
            st.markdown("**3. Despeje de la Difusividad Binaria Real (Ec. 5):**")
            st.latex(r"(p \mathscr{D}_{AB})_R = \frac{p \mathscr{D}_{AB}}{\left( p_{cAB} \right)^{2/3} \left( T_{cAB} \right)^{5/6} \left( \frac{1}{M_{AB}} \right)^{1/2}}")
            st.markdown("*Nota: En el código, la Ec. 5 se despeja matemáticamente para hallar $\mathscr{D}_{AB}$.*")
        # ---> FIN DE LA SECCIÓN DE FÓRMULAS <---

        # Definimos nuestra lista de moléculas polares (Puedes agregar agua u otros aquí a futuro)
        moleculas_polares = ['H2S', 'H2O', 'NH3', 'SO2']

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
                
                # Evaluación de polaridad: Si A o B están en la lista polar, la interacción se trata como polar
                es_interaccion_polar = (comp_base in moleculas_polares) or (comp_B in moleculas_polares)
                
                # Ejecutar la función con el switch de polaridad
                D_AB, M_AB, Tc_AB, Pc_AB, termino_R = calcular_difusividad_slattery_bird_estricto(
                    T, P, M_A, M_B, Tc_A, Tc_B, Pc_A, Pc_B, es_polar=es_interaccion_polar
                )
                
                # Agregamos las columnas intermedias
                resultados_comp.append({
                    'Gas (B)': comp_B,
                    'Tipo Interacción': 'Polar' if es_interaccion_polar else 'No Polar',
                    'M_AB': round(M_AB, 4),
                    'T_cAB [K]': round(Tc_AB, 4),
                    'P_cAB [atm]': round(Pc_AB, 4),
                    '(p D_AB)_R': round(termino_R, 6),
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
        st.subheader("Regla de Mezclado Multicomponente (Ley de Blanc)")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K` | Presión = `{P} bar`")
        
        # ---> 1. SECCIÓN DE FÓRMULAS <---
        with st.expander("📖 Ver fórmula de la Regla de Mezclado"):
            st.markdown("**Difusividad Efectiva del componente $i$ en la mezcla ($D_{im}$):**")
            st.latex(r"D_{im} = \frac{1 - y_i}{\sum_{\substack{j=1 \\ j \neq i}}^n \frac{y_j}{D_{ij}}}")
            st.markdown("*Donde $y_i$ y $y_j$ son las fracciones molares, y $D_{ij}$ es la difusividad binaria de cada par calculada con los métodos anteriores.*")
        
        st.markdown("---")
        
        # ---> 2. BARRA DE SELECCIÓN DE MODELO <---
        metodo_mezcla = st.radio(
            "1️⃣ Selecciona el modelo de interacciones binarias para calcular la mezcla:",
            ["Slattery-Bird (1958) - Polar/No Polar", "Chen y Othmer (1962)"],
            horizontal=True
        )
        
        # Preparamos variables auxiliares
        y_dict = dict(zip(df_comp['Componente'], df_comp['y_i']))
        moleculas_polares = ['H2S', 'H2O', 'NH3', 'SO2']
        resultados_mezcla = []
        
        # ---> 3. CÁLCULO DE LA TABLA GENERAL A T y P ACTUALES <---
        for comp_A in componentes:
            y_A = y_dict[comp_A]
            datos_A = df_comp[df_comp['Componente'] == comp_A].iloc[0]
            M_A, Tc_A, Pc_A, VcA = datos_A['M (g/mol)'], datos_A['T_c (K)'], datos_A['P_c (bar)'], datos_A['V_c (cm3/mol)']
            
            suma_denominador = 0.0
            
            for comp_B in componentes:
                if comp_A == comp_B:
                    continue
                    
                y_B = y_dict[comp_B]
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B, Tc_B, Pc_B, VcB = datos_B['M (g/mol)'], datos_B['T_c (K)'], datos_B['P_c (bar)'], datos_B['V_c (cm3/mol)']
                
                # Usamos el método seleccionado
                if "Slattery" in metodo_mezcla:
                    es_polar = (comp_A in moleculas_polares) or (comp_B in moleculas_polares)
                    D_AB, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(T, P, M_A, M_B, Tc_A, Tc_B, Pc_A, Pc_B, es_polar)
                else:
                    D_AB, _, _, _, _ = calcular_difusividad_chen_othmer(T, P, M_A, M_B, Tc_A, Tc_B, VcA, VcB)
                    
                suma_denominador += (y_B / D_AB)
            
            # Aplicamos la Ecuación de Blanc
            D_im = (1.0 - y_A) / suma_denominador if suma_denominador > 0 else 0
            
            resultados_mezcla.append({
                'Componente (i)': comp_A,
                'Fracción (y_i)': y_A,
                'Σ (y_j / D_ij)': round(suma_denominador, 4),
                '🧪 D_im Efectiva (cm²/s)': round(D_im, 6)
            })
            
        st.markdown(f"#### 📋 Tabla de Difusividad Efectiva de cada componente en la mezcla")
        df_mezcla = pd.DataFrame(resultados_mezcla)
        st.dataframe(df_mezcla, use_container_width=True, hide_index=True)
        
        st.markdown("---")
        
        # ---> 4. GRÁFICA UNIVERSAL (AMBOS MÉTODOS SIMULTÁNEOS) <---
        st.markdown("#### 📈 Análisis de Temperatura vs Difusividad Efectiva")
        st.write("Selecciona un componente para visualizar cómo varía su difusividad efectiva en la mezcla frente a cambios de temperatura (rango de 200 K a 1000 K), comparando ambos métodos a la vez.")
        
        comp_plot = st.selectbox("2️⃣ Selecciona el componente a analizar en la gráfica:", componentes)
        
        # Rango de temperaturas para la gráfica (20 puntos entre 200 y 1000 K)
        T_array = np.linspace(200.0, 1000.0, 20) 
        grafica_datos = []
        
        y_A_plot = y_dict[comp_plot]
        datos_A_plot = df_comp[df_comp['Componente'] == comp_plot].iloc[0]
        
        # Bucle para barrer las temperaturas y calcular por ambos métodos
        for t_val in T_array:
            suma_slattery = 0.0
            suma_chen = 0.0
            
            for comp_B in componentes:
                if comp_plot == comp_B: continue
                y_B = y_dict[comp_B]
                datos_B_plot = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                
                # --- Cálculo Slattery (Línea 1) ---
                es_polar = (comp_plot in moleculas_polares) or (comp_B in moleculas_polares)
                D_slat, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(
                    t_val, P, datos_A_plot['M (g/mol)'], datos_B_plot['M (g/mol)'], 
                    datos_A_plot['T_c (K)'], datos_B_plot['T_c (K)'], 
                    datos_A_plot['P_c (bar)'], datos_B_plot['P_c (bar)'], es_polar
                )
                suma_slattery += (y_B / D_slat)
                
                # --- Cálculo Chen-Othmer (Línea 2) ---
                D_chen, _, _, _, _ = calcular_difusividad_chen_othmer(
                    t_val, P, datos_A_plot['M (g/mol)'], datos_B_plot['M (g/mol)'], 
                    datos_A_plot['T_c (K)'], datos_B_plot['T_c (K)'], 
                    datos_A_plot['V_c (cm3/mol)'], datos_B_plot['V_c (cm3/mol)']
                )
                suma_chen += (y_B / D_chen)
            
            # Resultados para la temperatura actual
            D_im_slat = (1.0 - y_A_plot) / suma_slattery
            D_im_chen = (1.0 - y_A_plot) / suma_chen
            
            grafica_datos.append({
                'Temperatura (K)': t_val,
                'Slattery-Bird (1958)': D_im_slat,
                'Chen-Othmer (1962)': D_im_chen
            })
            
        # Proyectar la gráfica en Streamlit
        df_plot = pd.DataFrame(grafica_datos).set_index('Temperatura (K)')
        st.line_chart(df_plot, use_container_width=True)

# =====================================================================
# 🔵 SECCIÓN 2: LÍQUIDOS (SoyBean Oil)
# =====================================================================
elif seccion == "💧 SoyBean Oil":
    st.info("📌 Sección reservada para el cálculo en fase líquida.")