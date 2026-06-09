import streamlit as st
import pandas as pd
import numpy as np
import math
import matplotlib.pyplot as plt


# =====================================================================
# CONFIGURACIÓN DE LA PÁGINA (UI)
# =====================================================================
st.set_page_config(page_title="Simulador de Difusividad Másica", layout="wide")
st.title("🧪 Simulador de Coeficientes de Difusividad Másica")

# --- NAVEGACIÓN LATERAL ---
st.sidebar.title("Navegación")
seccion = st.sidebar.radio("Selecciona la Mezcla:", ["💨 Coke Oven Gas", "💧 Thinner"])
st.sidebar.markdown("---")

st.sidebar.header("⚙️ Condiciones del Sistema")
T = st.sidebar.number_input("Temperatura (K)", min_value=1.0, max_value=2000.0, value=298.15, step=5.0)
P = st.sidebar.number_input("Presión (bar)", min_value=0.01, max_value=500.0, value=1.013, step=0.1)


# =====================================================================
# 🟢 SECCIÓN 1: GASES (Coke Oven Gas)
# =====================================================================
if seccion == "💨 Coke Oven Gas":
    st.info("📌 Sistema Multicomponente: Coke Oven Gas")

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
    tab1, tab2, tab3 = st.tabs(["📊 Método 1: Slattery-Bird", "📈 Método 2: Chen-Othmer", "🧩 Regla de Burghardt y Krupiczka, 1975"])    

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

    
    # --- PESTAÑA REGLA DE MEZCLADO (Burghardt y Krupiczka, 1975) ---
    with tab3:
        st.subheader("Difusividad Efectiva (Aproximación de Burghardt y Krupiczka, 1975)")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K` | Presión = `{P} bar`")
        
        with st.expander("📖 Ver fórmula de Burghardt y Krupiczka"):
            st.markdown("**Modelo Diagonal para Mezclas Multicomponentes:**")
            st.latex(r"D_{i, \text{eff}} = \frac{1}{\frac{y_i}{D_{in}} + \sum_{\substack{j=1 \\ j \neq i}}^N \frac{y_j}{D_{ij}}}")
            st.markdown("*Donde el componente 'n' es el gas portador mayoritario (H₂).*")
        
        st.markdown("---")
        
        metodo_mezcla = st.radio(
            "1️⃣ Selecciona el modelo de interacciones binarias:",
            ["Slattery-Bird (1958) - Polar/No Polar", "Chen y Othmer (1962)"],
            horizontal=True
        )
        
        y_dict = dict(zip(df_comp['Componente'], df_comp['y_i']))
        moleculas_polares = ['H2S', 'H2O', 'NH3', 'SO2']
        resultados_mezcla = []
        
        gas_portador = 'H2' # Se define H2 como el gas n (solvente/portador)
        
        for comp_A in componentes:
            y_A = y_dict[comp_A]
            datos_A = df_comp[df_comp['Componente'] == comp_A].iloc[0]
            M_A, Tc_A, Pc_A, VcA = datos_A['M (g/mol)'], datos_A['T_c (K)'], datos_A['P_c (bar)'], datos_A['V_c (cm3/mol)']
            
            suma_denominador = 0.0
            D_in = 0.0 # Difusividad con el gas portador
            
            # --- 1. Calcular la sumatoria de los demás gases ---
            for comp_B in componentes:
                if comp_A == comp_B:
                    continue
                    
                y_B = y_dict[comp_B]
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B, Tc_B, Pc_B, VcB = datos_B['M (g/mol)'], datos_B['T_c (K)'], datos_B['P_c (bar)'], datos_B['V_c (cm3/mol)']
                
                # Calcular D_ij
                if "Slattery" in metodo_mezcla:
                    es_polar = (comp_A in moleculas_polares) or (comp_B in moleculas_polares)
                    D_AB, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(T, P, M_A, M_B, Tc_A, Tc_B, Pc_A, Pc_B, es_polar)
                else:
                    D_AB, _, _, _, _ = calcular_difusividad_chen_othmer(T, P, M_A, M_B, Tc_A, Tc_B, VcA, VcB)
                
                suma_denominador += (y_B / D_AB)
                
                # Guardamos la difusividad con el portador (n)
                if comp_B == gas_portador:
                    D_in = D_AB
            
            # --- 2. Calcular D_in si el componente analizado es el mismo portador (Auto-difusividad) ---
            if comp_A == gas_portador:
                if "Slattery" in metodo_mezcla:
                    es_polar = (comp_A in moleculas_polares)
                    D_in, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(T, P, M_A, M_A, Tc_A, Tc_A, Pc_A, Pc_A, es_polar)
                else:
                    D_in, _, _, _, _ = calcular_difusividad_chen_othmer(T, P, M_A, M_A, Tc_A, Tc_A, VcA, VcA)

            # --- 3. Aplicar Ecuación Burghardt y Krupiczka ---
            termino_corrector = (y_A / D_in) if D_in > 0 else 0.0
            D_im = 1.0 / (suma_denominador + termino_corrector)
            
            resultados_mezcla.append({
                'Componente (i)': comp_A,
                'Fracción (y_i)': y_A,
                'Σ (y_j/D_ij)': round(suma_denominador, 4),
                'Corrector (y_i/D_in)': round(termino_corrector, 4),
                '🧪 D_eff (cm²/s)': round(D_im, 6)
            })
            
        st.markdown(f"#### 📋 Tabla de Difusividad Efectiva (Método: Burghardt & Krupiczka)")
        df_mezcla = pd.DataFrame(resultados_mezcla)
        st.dataframe(df_mezcla, use_container_width=True, hide_index=True)

        # =====================================================================
        # 📈 SECCIÓN DE LA GRÁFICA DE DIFUSIVIDAD VS TEMPERATURA
        # =====================================================================
        st.markdown("---")
        st.subheader("📈 Análisis de Sensibilidad: Difusividad vs. Temperatura")
        st.markdown("Selecciona un componente para ver cómo cambia su difusividad efectiva según la temperatura y comparar ambos métodos binarios.")

        # 1. Selector dinámico del componente a graficar
        comp_graficar = st.selectbox(
            "Selecciona el componente para la gráfica:",
            componentes,
            index=componentes.index('CH4') if 'CH4' in componentes else 0
        )
        
        # 2. Generar el rango de temperaturas (Ej: de 300K a 1000K con pasos de 25K)
        rango_T = list(range(300, 1025, 25))
        
        # Listas para almacenar los resultados del gráfico
        deff_slattery = []
        deff_chen = []
        
        gas_portador = 'H2' # Mantenemos H2 como solvente fijo
        
        # Datos del componente seleccionado (Componente A)
        datos_A = df_comp[df_comp['Componente'] == comp_graficar].iloc[0]
        y_A = y_dict[comp_graficar]
        M_A, Tc_A, Pc_A, VcA = datos_A['M (g/mol)'], datos_A['T_c (K)'], datos_A['P_c (bar)'], datos_A['V_c (cm3/mol)']
        
        # 3. Bucle para calcular la difusividad efectiva a cada temperatura del rango
        for T_loop in rango_T:
            
            # --- CÁLCULO PARA SLATTERY-BIRD ---
            suma_slattery = 0.0
            D_in_slattery = 0.0
            
            for comp_B in componentes:
                if comp_graficar == comp_B:
                    continue
                y_B = y_dict[comp_B]
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B, Tc_B, Pc_B, VcB = datos_B['M (g/mol)'], datos_B['T_c (K)'], datos_B['P_c (bar)'], datos_B['V_c (cm3/mol)']
                
                es_polar = (comp_graficar in moleculas_polares) or (comp_B in moleculas_polares)
                D_AB, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(T_loop, P, M_A, M_B, Tc_A, Tc_B, Pc_A, Pc_B, es_polar)
                
                suma_slattery += (y_B / D_AB)
                if comp_B == gas_portador:
                    D_in_slattery = D_AB
                    
            if comp_graficar == gas_portador:
                es_polar = (comp_graficar in moleculas_polares)
                D_in_slattery, _, _, _, _ = calcular_difusividad_slattery_bird_estricto(T_loop, P, M_A, M_A, Tc_A, Tc_A, Pc_A, Pc_A, es_polar)
                
            corr_slattery = (y_A / D_in_slattery) if D_in_slattery > 0 else 0.0
            deff_slattery.append(1.0 / (suma_slattery + corr_slattery))
            
            # --- CÁLCULO PARA CHEN-OTHMER ---
            suma_chen = 0.0
            D_in_chen = 0.0
            
            for comp_B in componentes:
                if comp_graficar == comp_B:
                    continue
                y_B = y_dict[comp_B]
                datos_B = df_comp[df_comp['Componente'] == comp_B].iloc[0]
                M_B, Tc_B, Pc_B, VcB = datos_B['M (g/mol)'], datos_B['T_c (K)'], datos_B['P_c (bar)'], datos_B['V_c (cm3/mol)']
                
                D_AB, _, _, _, _ = calcular_difusividad_chen_othmer(T_loop, P, M_A, M_B, Tc_A, Tc_B, VcA, VcB)
                
                suma_chen += (y_B / D_AB)
                if comp_B == gas_portador:
                    D_in_chen = D_AB
                    
            if comp_graficar == gas_portador:
                D_in_chen, _, _, _, _ = calcular_difusividad_chen_othmer(T_loop, P, M_A, M_A, Tc_A, Tc_A, VcA, VcA)
                
            corr_chen = (y_A / D_in_chen) if D_in_chen > 0 else 0.0
            deff_chen.append(1.0 / (suma_chen + corr_chen))

        # 4. Construir el DataFrame para graficar
        df_grafica = pd.DataFrame({
            'Temperatura (K)': rango_T,
            'Slattery-Bird (1958)': deff_slattery,
            'Chen-Othmer (1962)': deff_chen
        })
        
        # 5. Crear la gráfica estática con Matplotlib
        import matplotlib.pyplot as plt
        
        # Crear la figura y los ejes
        fig, ax = plt.subplots(figsize=(8, 5))
        
        # Graficar Slattery-Bird (Línea sólida azul con marcadores redondos)
        ax.plot(
            df_grafica['Temperatura (K)'], 
            df_grafica['Slattery-Bird (1958)'], 
            label='Slattery-Bird (1958)', 
            color='#1f77b4', 
            marker='o', 
            linestyle='-',
            markersize=4
        )
        
        # Graficar Chen-Othmer (Línea discontinua naranja con marcadores cuadrados)
        ax.plot(
            df_grafica['Temperatura (K)'], 
            df_grafica['Chen-Othmer (1962)'], 
            label='Chen-Othmer (1962)', 
            color='#ff7f0e', 
            marker='s', 
            linestyle='--',
            markersize=4
        )
        
        # Estilizar la gráfica para que quede tipo artículo científico
        ax.set_title(f"Difusividad Efectiva vs Temperatura ({comp_graficar})", fontsize=12, fontweight='bold')
        ax.set_xlabel("Temperatura (K)", fontsize=11)
        ax.set_ylabel("D_eff (cm²/s)", fontsize=11)
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.legend(loc='best', frameon=True, shadow=True)
        
        # Mostrar la gráfica en Streamlit
        st.pyplot(fig)


# =====================================================================
# 💧 SECCIÓN 2: LÍQUIDOS (Thinner)
# =====================================================================
elif seccion == "💧 Thinner":
    st.info("📌 Sistema Multicomponente Líquido: Thinner")
    
    # ==========================================
    # 1. BASE DE DATOS DEL THINNER
    # ==========================================
    compuestos = {
        "Tolueno": {"x": 0.30, "M": 92.14, "V": 106.8, "mu": 0.59, "Hvap": 38.1},
        "n-Hexano": {"x": 0.25, "M": 86.18, "V": 131.6, "mu": 0.316, "Hvap": 28.9},
        "Acetona": {"x": 0.15, "M": 58.08, "V": 74.0, "mu": 0.30, "Hvap": 29.1},
        "Metanol": {"x": 0.10, "M": 32.04, "V": 40.7, "mu": 0.54, "Hvap": 35.2},
        "Acetato de etilo": {"x": 0.20, "M": 88.11, "V": 98.5, "mu": 0.44, "Hvap": 31.9}
    }
    nombres = list(compuestos.keys())

    # =====================================================================
    # 🛠️ FUNCIONES MATEMÁTICAS (Líquidos)
    # =====================================================================
    def calcular_reddy_doraiswamy(T_val, soluto, solvente):
        V1 = compuestos[soluto]["V"]
        V2 = compuestos[solvente]["V"]
        M = compuestos[solvente]["M"]
        mu = compuestos[solvente]["mu"]
        
        relacion = V2 / V1
        C = 10 if relacion <= 1.5 else 8.5
        
        D12 = (C * 1e-8 * (np.sqrt(M) * T_val) / (mu * V1**(1/3) * V2**(1/3)))
        return D12, relacion, C, V1, V2

    def calcular_sitaraman(T_val, soluto, solvente):
        Ms = compuestos[solvente]["M"]
        Vm = compuestos[soluto]["V"]
        mu = compuestos[solvente]["mu"]
        Ls = compuestos[solvente]["Hvap"]
        Lb = compuestos[soluto]["Hvap"]
        
        termino = ((Ms**0.5) * (Ls**(1/3)) * T_val) / (mu * (Vm**0.5) * (Lb**0.3))
        D = 5.4e-8 * (termino**0.93)
        return D, termino, Ms, Vm, Ls, Lb

    # ==========================================
    # 2. PESTAÑAS (TABS) DE TRABAJO
    # ==========================================
    tab1, tab2, tab3 = st.tabs(["📊 Método 1: Reddy-Doraiswamy", "📈 Método 2: Sitaraman et al.", "🧩 Regla de Mezclado Leffler-Cullinan"])

    # --- PESTAÑA MÉTODO 1 (Reddy-Doraiswamy) ---
    with tab1:
        st.subheader("Cálculo de Difusividad Binaria ($D_{AB}$) - Método de Reddy-Doraiswamy")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K`")
        st.markdown("---")
        
        with st.expander("📖 Ver fórmula de Reddy-Doraiswamy"):
            st.latex(r"D_{AB} = \frac{C \times 10^{-8} \sqrt{M_B} \, T}{\mu_B \, V_A^{1/3} V_B^{1/3}}")
            st.markdown("*Donde $C=10$ si $V_B/V_A \leq 1.5$, y $C=8.5$ en caso contrario.*")
        
        for comp_base in nombres:
            resultados_comp = []
            
            for comp_B in nombres:
                if comp_base == comp_B: continue
                
                D_AB, relacion, C_val, V_A, V_B = calcular_reddy_doraiswamy(T, comp_base, comp_B)
                
                resultados_comp.append({
                    'Solvente (B)': comp_B,
                    'V_A (Soluto)': round(V_A, 2),
                    'V_B (Solvente)': round(V_B, 2),
                    'Relación V_B/V_A': round(relacion, 3),
                    'Constante C': C_val,
                    '🧪 D_AB (cm²/s)': f"{D_AB:.3e}"
                })
                
            st.markdown(f"#### 🔵 Interacciones como soluto para **{comp_base}**")
            df_resultados_comp = pd.DataFrame(resultados_comp)
            st.dataframe(df_resultados_comp, use_container_width=True, hide_index=True)

    # --- PESTAÑA MÉTODO 2 (Sitaraman et al.) ---
    with tab2:
        st.subheader("Cálculo de Difusividad Binaria ($D_{AB}$) - Método Sitaraman, Ibrahim y Kuloor")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K`")
        st.markdown("---")

        with st.expander("📖 Ver fórmula de Sitaraman et al."):
            st.latex(r"D_{AB} = 5.4 \times 10^{-8} \left[ \frac{M_B^{0.5} L_B^{1/3} T}{\mu_B V_A^{0.5} L_A^{0.3}} \right]^{0.93}")
            st.markdown("*Donde $L$ representa el calor latente de vaporización ($H_{vap}$).*")

        for comp_base in nombres:
            resultados_comp = []
            
            for comp_B in nombres:
                if comp_base == comp_B: continue
                
                D_AB, termino, M_B, V_A, L_B, L_A = calcular_sitaraman(T, comp_base, comp_B)
                
                resultados_comp.append({
                    'Solvente (B)': comp_B,
                    'M_B': round(M_B, 2),
                    'V_A': round(V_A, 2),
                    'L_B (Hvap solv)': round(L_B, 2),
                    'L_A (Hvap soluto)': round(L_A, 2),
                    'Término base': round(termino, 2),
                    '🧪 D_AB (cm²/s)': f"{D_AB:.3e}"
                })
                
            st.markdown(f"#### 🟠 Interacciones como soluto para **{comp_base}**")
            df_resultados_comp = pd.DataFrame(resultados_comp)
            st.dataframe(df_resultados_comp, use_container_width=True, hide_index=True)

   # --- PESTAÑA REGLA DE MEZCLADO (LEFFLER-CULLINAN) ---
    with tab3:
        st.subheader("Difusividad Efectiva en Mezcla Líquida (Ecuación de Leffler-Cullinan)")
        st.markdown(f"**Condiciones actuales:** Temperatura = `{T} K`")
        
        with st.expander("📖 Ver Ecuación de Mezclado (Leffler-Cullinan)"):
            st.latex(r"D_{im} = \frac{1}{\mu_m} \prod_{\substack{j=1 \\ j \neq i}}^n (D_{ij} \cdot \mu_j)^{x_j}")
            st.markdown(r"Donde $x_j$ son las fracciones molares renormalizadas sin el soluto i: $x_j = x_j^{mezcla} / (1 - x_i)$")
            st.markdown(r"Y $\mu_m = \exp\left(\sum x_k \ln(\mu_k)\right)$ es la viscosidad de la mezcla estimada por Grunberg-Nissan en cP.")
        
        st.markdown("---")
        
        metodo_mezcla_liq = st.radio(
            "1️⃣ Selecciona el modelo de interacciones binarias para la mezcla:",
            ["Reddy-Doraiswamy", "Sitaraman, Ibrahim y Kuloor"],
            horizontal=True
        )

        # 1. Calcular viscosidad de la mezcla (mu_m) con regla logarítmica (Grunberg-Nissan)
        import math
        ln_mu_m = sum(compuestos[k]["x"] * math.log(compuestos[k]["mu"]) for k in nombres)
        mu_m = math.exp(ln_mu_m)
        st.info(f"💧 **Viscosidad calculada de la mezcla ($\mu_m$):** `{mu_m:.4f} cP`")

        resultados_mezcla = []
        
        # 2. Bucle principal de Leffler-Cullinan CORREGIDO
        for comp_A in nombres:
            x_A = compuestos[comp_A]["x"]
            producto_numerador = 1.0  # Inicializamos en 1.0 para la productoria
            
            # Renormalizar x_j para los solventes: suma de fracciones sin i
            sum_x_solventes = 1.0 - x_A
            
            # Evitar división por cero si x_A = 1
            if sum_x_solventes < 1e-9:
                resultados_mezcla.append({
                    'Componente (i)': comp_A,
                    'Fracción (x_i)': x_A,
                    'Π (Dij·μj)^xj': "N/A",
                    '🧪 D_mezcla (cm²/s)': "N/A"
                })
                continue
            
            for comp_B in nombres:
                if comp_A == comp_B: 
                    continue
                
                # CORRECCIÓN CLAVE 1: usar x_j renormalizado
                x_B_original = compuestos[comp_B]["x"]
                x_B_renormalizado = x_B_original / sum_x_solventes
                
                mu_B = compuestos[comp_B]["mu"]
                
                if "Reddy" in metodo_mezcla_liq:
                    D_AB, _, _, _, _ = calcular_reddy_doraiswamy(T, comp_A, comp_B)
                else:
                    D_AB, _, _, _, _, _ = calcular_sitaraman(T, comp_A, comp_B)
                
                # CORRECCIÓN CLAVE 2: Acumular (*=) y elevar a la potencia (**)
                producto_numerador *= (D_AB * mu_B) ** x_B_renormalizado
            
            D_im = producto_numerador / mu_m if mu_m > 0 else 0.0
            
            resultados_mezcla.append({
                'Componente (i)': comp_A,
                'Fracción (x_i)': x_A,
                'Π (Dij·μj)^xj': f"{producto_numerador:.3e}",
                '🧪 D_mezcla (cm²/s)': f"{D_im:.3e}"
            })
            
        st.markdown(f"#### 📋 Tabla de Difusividad Efectiva (Método: {metodo_mezcla_liq})")
        df_mezcla = pd.DataFrame(resultados_mezcla)
        st.dataframe(df_mezcla, use_container_width=True, hide_index=True)

        # =====================================================================
        # 📈 SECCIÓN DE LA GRÁFICA LÍQUIDA VS TEMPERATURA
        # =====================================================================
        st.markdown("---")
        st.subheader("📈 Análisis de Sensibilidad: Difusividad vs. Temperatura")
        st.markdown("Selecciona un componente del Thinner para ver cómo cambia su difusividad efectiva (Leffler-Cullinan) según la temperatura.")
        
        comp_graficar_liq = st.selectbox("Selecciona el componente a analizar en la gráfica:", nombres)
        
        rango_T_liq = list(range(280, 365, 5))
        deff_reddy_plot = []
        deff_sita_plot = []
        
        # Preparar la renormalización para el componente de la gráfica
        x_A_graf = compuestos[comp_graficar_liq]["x"]
        sum_x_solventes_graf = 1.0 - x_A_graf
        
        for T_loop in rango_T_liq:
            producto_reddy_loop = 1.0
            producto_sita_loop = 1.0
            
            # Solo graficamos si el componente no es puro (evitar error div 0)
            if sum_x_solventes_graf > 1e-9:
                for comp_B in nombres:
                    if comp_graficar_liq == comp_B: continue
                    
                    x_B_original = compuestos[comp_B]["x"]
                    # CORRECCIÓN CLAVE 3: Usar fracciones renormalizadas en la gráfica
                    x_B_renormalizado = x_B_original / sum_x_solventes_graf
                    mu_B = compuestos[comp_B]["mu"]
                    
                    D_R, _, _, _, _ = calcular_reddy_doraiswamy(T_loop, comp_graficar_liq, comp_B)
                    D_S, _, _, _, _, _ = calcular_sitaraman(T_loop, comp_graficar_liq, comp_B)
                    
                    # Productorias para la gráfica usando el exponente renormalizado
                    producto_reddy_loop *= (D_R * mu_B) ** x_B_renormalizado
                    producto_sita_loop *= (D_S * mu_B) ** x_B_renormalizado
                    
                # Calcular la difusividad efectiva final y guardarla
                deff_reddy_plot.append(producto_reddy_loop / mu_m)
                deff_sita_plot.append(producto_sita_loop / mu_m)
            else:
                deff_reddy_plot.append(0.0)
                deff_sita_plot.append(0.0)
            
        df_grafica_liq = pd.DataFrame({
            'Temperatura (K)': rango_T_liq,
            'Reddy-Doraiswamy': deff_reddy_plot,
            'Sitaraman et al.': deff_sita_plot
        })
        
        fig_liq, ax_liq = plt.subplots(figsize=(8, 5))
        
        ax_liq.plot(df_grafica_liq['Temperatura (K)'], df_grafica_liq['Reddy-Doraiswamy'], label='Reddy-Doraiswamy', color='#1f77b4', marker='o', linestyle='-', markersize=4)
        ax_liq.plot(df_grafica_liq['Temperatura (K)'], df_grafica_liq['Sitaraman et al.'], label='Sitaraman et al.', color='#ff7f0e', marker='s', linestyle='--', markersize=4)
        
        ax_liq.set_title(f"Difusividad Efectiva (Leffler-Cullinan) vs Temperatura\n({comp_graficar_liq} en Thinner)", fontsize=12, fontweight='bold')
        ax_liq.set_xlabel("Temperatura (K)", fontsize=11)
        ax_liq.set_ylabel("D_mezcla (cm²/s)", fontsize=11)
        ax_liq.grid(True, linestyle='--', alpha=0.6)
        ax_liq.legend(loc='best', frameon=True, shadow=True)
        
        st.pyplot(fig_liq)


        