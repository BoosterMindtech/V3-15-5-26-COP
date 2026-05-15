
import streamlit as st
import math, json
from pathlib import Path
from datetime import datetime, timedelta
import requests
import pandas as pd
import plotly.graph_objects as go

try:
    from CoolProp.CoolProp import PropsSI
    COOLPROP_OK = True
except ImportError:
    COOLPROP_OK = False

st.set_page_config(page_title="HVAC Predictive Diagnostics V3", page_icon="🔬", layout="wide")
HISTORY_FILE = "history.json"
PRESETS = {
    "Pequena": {"tie":12.0,"toe":8.0,"tic":30.0,"toc":34.0,"pel":45.0,"aux":5.0,"p1":4.5,"T1":12.0,"p2":18.0,"T2":85.0,"p3":17.5,"T3":38.0,"eta_is":0.72},
    "Mediana": {"tie":12.0,"toe":7.0,"tic":30.0,"toc":35.0,"pel":90.0,"aux":5.0,"p1":4.8,"T1":13.0,"p2":19.0,"T2":88.0,"p3":18.5,"T3":39.0,"eta_is":0.74},
    "Grande": {"tie":13.0,"toe":7.0,"tic":31.0,"toc":36.0,"pel":180.0,"aux":10.0,"p1":5.0,"T1":14.0,"p2":20.0,"T2":90.0,"p3":19.5,"T3":40.0,"eta_is":0.76},
}
REF_TABLES = {
    "R134a": {"h_liq": lambda T: 200+1.40*T, "h_vap": lambda T: 392+0.45*T, "cp_v": 0.92, "cp_l": 1.46},
    "R410A": {"h_liq": lambda T: 200+1.55*T, "h_vap": lambda T: 420+0.50*T, "cp_v": 1.05, "cp_l": 1.55},
    "R32": {"h_liq": lambda T: 200+1.45*T, "h_vap": lambda T: 500+0.55*T, "cp_v": 1.10, "cp_l": 1.50},
    "R407C": {"h_liq": lambda T: 200+1.42*T, "h_vap": lambda T: 410+0.48*T, "cp_v": 0.98, "cp_l": 1.48},
    "R22": {"h_liq": lambda T: 200+1.20*T, "h_vap": lambda T: 400+0.46*T, "cp_v": 0.85, "cp_l": 1.26},
    "R290": {"h_liq": lambda T: 200+2.30*T, "h_vap": lambda T: 530+0.50*T, "cp_v": 1.68, "cp_l": 2.30},
}
T_SAT = {
    "R134a": lambda p: -42.8+27.5*math.log(max(p,0.01)),
    "R410A": lambda p: -55.0+24.0*math.log(max(p,0.01)),
    "R32": lambda p: -52.0+25.0*math.log(max(p,0.01)),
    "R407C": lambda p: -50.0+26.0*math.log(max(p,0.01)),
    "R22": lambda p: -45.0+27.0*math.log(max(p,0.01)),
    "R290": lambda p: -45.0+26.0*math.log(max(p,0.01)),
}
CP=4.186; RHO=1000.0

def init_state():
    p = PRESETS[st.session_state.get('size','Pequena')]
    for k,v in p.items():
        st.session_state.setdefault(k, v)
    st.session_state.setdefault('has_flow', True)
    st.session_state.setdefault('fuente', 'Manual')
    st.session_state.setdefault('metodo', 'Metodo 1 - Agua/Aire')
    st.session_state.setdefault('ref', 'R410A')


def load_history():
    if Path(HISTORY_FILE).exists():
        with open(HISTORY_FILE) as f:
            return json.load(f)
    return []

def save_history(r):
    data = load_history()
    data.append(r)
    if len(data)>500: data = data[-500:]
    with open(HISTORY_FILE,'w') as f:
        json.dump(data,f)

def q_kw(flow,dt):
    return RHO*CP*(flow/3600.0)*dt/1000.0

def get_enthalpies(ref,p1,T1,p2,T2,p3,T3,eta_is):
    tab=REF_TABLES.get(ref, REF_TABLES['R134a'])
    tsat=T_SAT.get(ref, T_SAT['R134a'])
    if COOLPROP_OK:
        try:
            rname='Propane' if ref=='R290' else ref
            h1=PropsSI('H','P',p1*1e5,'T',T1+273.15,rname)/1000
            h2r=PropsSI('H','P',p2*1e5,'T',T2+273.15,rname)/1000
            h3=PropsSI('H','P',p3*1e5,'T',T3+273.15,rname)/1000
            s1=PropsSI('S','P',p1*1e5,'T',T1+273.15,rname)/1000
            h2s=PropsSI('H','P',p2*1e5,'S',s1*1000,rname)/1000
            T_evap_sat=PropsSI('T','P',p1*1e5,'Q',1,rname)-273.15
            T_cond_sat=PropsSI('T','P',p3*1e5,'Q',0,rname)-273.15
            return h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,'CoolProp'
        except:
            pass
    T_evap_sat=tsat(p1); T_cond_sat=tsat(p3)
    h1=tab['h_vap'](T_evap_sat)+tab['cp_v']*max(T1-T_evap_sat,0)
    h3=tab['h_liq'](T_cond_sat)-tab['cp_l']*max(T_cond_sat-T3,0)
    dh_is=(h1-tab['h_liq'](T_evap_sat))*0.35*(p2/p1-1)
    h2s=h1+dh_is; h2r=h1+dh_is/eta_is
    return h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,'Tablas aprox.'

def diag_agua(dt_e, dt_c, T_L, T_H, cop_r, cop_hp, cop_cr, cop_chp, has_flow, q_frio, q_calor, w_in):
    diags=[]
    dt_cycle = T_H - T_L
    eta_R = cop_r/cop_cr*100 if cop_cr>0 else 0
    if has_flow:
        if eta_R >= 55: diags.append(('ok','COP chiller CORRECTO',f'COP={cop_r:.2f}, η={eta_R:.1f}% del Carnot.','Global'))
        elif eta_R >= 35: diags.append(('warn','COP chiller REDUCIDO',f'COP={cop_r:.2f}, η={eta_R:.1f}%. Revisar mantenimiento.','Global'))
        else: diags.append(('bad','COP chiller MUY BAJO',f'COP={cop_r:.2f}, η={eta_R:.1f}%. Intervención necesaria.','Global'))
        bal_err = abs((q_calor-q_frio)-w_in)/w_in*100 if w_in>0 else 0
        if bal_err < 10: diags.append(('ok','Balance energético CORRECTO',f'Error={bal_err:.1f}%. Sensores consistentes.','Medición'))
        elif bal_err < 20: diags.append(('warn','Balance con DESVÍO',f'Error={bal_err:.1f}%. Revisar caudalímetros/sondas.','Medición'))
        else: diags.append(('bad','Balance INCORRECTO',f'Error={bal_err:.1f}%. Posible fallo de sensor o fuga.','Medición'))
    else:
        sei = w_in / max(abs(dt_cycle), 0.1)
        diags.append(('ok' if abs(dt_cycle) < 25 else 'warn', f'SEI relativo: {sei:.2f}', 'Modo sin caudalímetros: comparar contra baseline.','Global'))
    if 2 <= dt_e <= 8: diags.append(('ok', f'DeltaT evap OK: {dt_e:.1f} C', 'Rango típico en agua helada.','Evaporador'))
    elif dt_e > 8: diags.append(('warn', f'DeltaT evap ALTO: {dt_e:.1f} C', 'Posible caudal bajo, fouling o intercambio insuficiente.','Evaporador'))
    else: diags.append(('warn', f'DeltaT evap BAJO: {dt_e:.1f} C', 'Posible caudal excesivo o carga parcial.','Evaporador'))
    if 2 <= dt_c <= 8: diags.append(('ok', f'DeltaT cond OK: {dt_c:.1f} C', 'Rango típico en condensación.','Condensador'))
    elif dt_c > 8: diags.append(('warn', f'DeltaT cond ALTO: {dt_c:.1f} C', 'Posible fouling o agua de torre caliente.','Condensador'))
    else: diags.append(('warn', f'DeltaT cond BAJO: {dt_c:.1f} C', 'Posible caudal alto o poca carga.','Condensador'))
    if 12 <= dt_cycle <= 35: diags.append(('ok', f'DeltaT ciclo OK: {dt_cycle:.1f} C', 'Separación térmica normal entre evaporación y condensación.','Ciclo'))
    elif dt_cycle > 35: diags.append(('warn', f'DeltaT ciclo ALTO: {dt_cycle:.1f} C', 'Compresor trabajando con mucha elevación térmica.','Ciclo'))
    else: diags.append(('warn', f'DeltaT ciclo BAJO: {dt_cycle:.1f} C', 'Carga parcial o condiciones atípicas.','Ciclo'))
    return diags, eta_R, dt_cycle

def diag_ciclo(T_evap_sat,T_cond_sat,T1,T2,T3,p1,p2,h1,h2r,h3,h2s,eta_is,cop_r,cop_cr):
    SH=T1-T_evap_sat; SC=T_cond_sat-T3; PR=p2/p1; eta_rel=cop_r/cop_cr*100 if cop_cr>0 else 0
    diags=[]
    if eta_rel >= 55: diags.append(('ok','COP ciclo CORRECTO',f'η={eta_rel:.1f}% del Carnot.','Global'))
    elif eta_rel >= 35: diags.append(('warn','COP ciclo REDUCIDO',f'η={eta_rel:.1f}%. Revisar componentes.','Global'))
    else: diags.append(('bad','COP ciclo MUY BAJO',f'η={eta_rel:.1f}%. Intervención necesaria.','Global'))
    if 4 <= SH <= 10: diags.append(('ok',f'SH NORMAL: {SH:.1f} C','Válvula correctamente ajustada.','Válvula/Evap'))
    elif SH > 10: diags.append(('warn' if SH<=20 else 'bad', f'SH ALTO: {SH:.1f} C', 'Válvula cerrada en exceso, carga baja o fouling evaporador.','Válvula/Evap'))
    else: diags.append(('bad', f'SH BAJO: {SH:.1f} C', 'Riesgo de retorno de líquido al compresor.','Válvula/Compresor'))
    if 3 <= SC <= 8: diags.append(('ok', f'SC NORMAL: {SC:.1f} C','Condensador y carga correctos.','Condensador'))
    elif SC < 3: diags.append(('warn' if SC>=0 else 'bad', f'SC BAJO: {SC:.1f} C', 'Carga insuficiente, fouling o T de condensación alta.','Condensador/Ref'))
    else: diags.append(('warn', f'SC ALTO: {SC:.1f} C', 'Posible exceso de carga refrigerante.','Condensador'))
    if eta_is >= 0.70: diags.append(('ok', f'Compresor EFICIENTE: {eta_is*100:.0f} %','Buen estado mecánico.','Compresor'))
    elif eta_is >= 0.55: diags.append(('warn', f'Compresor DEGRADADO: {eta_is*100:.0f} %','Posible desgaste interno.','Compresor'))
    else: diags.append(('bad', f'Compresor EN MAL ESTADO: {eta_is*100:.0f} %','Probable avería interna.','Compresor'))
    if 2.5 <= PR <= 5.0: diags.append(('ok', f'PR NORMAL: {PR:.2f}','Rango típico.','Ciclo'))
    elif PR > 5.0: diags.append(('warn' if PR<=7 else 'bad', f'PR ALTA: {PR:.2f}','Condensador sucio o setpoints malos.','Condensador'))
    else: diags.append(('warn', f'PR BAJA: {PR:.2f}','Posible exceso de refrigerante o carga parcial.','Ciclo'))
    if 60 <= T2 <= 100: diags.append(('ok', f'T descarga NORMAL: {T2:.1f} C','Dentro de rango habitual.','Compresor'))
    elif T2 > 100: diags.append(('bad', f'T descarga MUY ALTA: {T2:.1f} C', 'Riesgo de daño al compresor.','Compresor'))
    else: diags.append(('warn', f'T descarga BAJA: {T2:.1f} C','Puede indicar retorno de líquido o carga parcial.','Compresor'))
    return diags, SH, SC, PR, eta_rel

def load_miniserver(path='miniserver_data.json'):
    if Path(path).exists():
        with open(path) as f:
            return json.load(f)
    return {}

def save_record(r):
    hist=load_history(); hist.append(r); hist=hist[-500:]
    with open(HISTORY_FILE,'w') as f: json.dump(hist,f)

def render_diags(diags):
    for lvl,tit,det,comp in diags:
        fn = st.success if lvl=='ok' else st.warning if lvl=='warn' else st.error
        fn(f'[{comp}] {tit} — {det}')

def render_history(method):
    data = [r for r in load_history() if r.get('method')==method]
    if not data:
        st.info('Sin histórico todavía.')
        return
    df = pd.DataFrame(data)
    df['ts'] = pd.to_datetime(df['ts'])
    fig=go.Figure()
    for col,color in [('cop_real','#1f77b4'), ('eff_pct','#2ca02c'), ('eta_is','#ff7f0e')]:
        if col in df.columns:
            fig.add_trace(go.Scatter(x=df['ts'], y=df[col], name=col, mode='lines+markers', line=dict(color=color, width=2)))
    fig.update_layout(height=330, paper_bgcolor='white', plot_bgcolor='#f8fafc', margin=dict(l=30,r=30,t=40,b=30), title='Histórico')
    st.plotly_chart(fig, use_container_width=True)
    st.dataframe(df, use_container_width=True)
    st.download_button('Descargar CSV', df.to_csv(index=False).encode('utf-8'), 'historico_hvac.csv', 'text/csv')

st.markdown('## 🔬 HVAC Predictive Diagnostics V3')
if not COOLPROP_OK:
    st.info('CoolProp no instalado: se usan tablas internas aproximadas.')
init_state()
with st.sidebar:
    st.markdown('## Configuración')
    st.session_state['fuente'] = st.radio('Fuente de datos', ['Manual', 'ThingsBoard API', 'Loxone Miniserver'], key='fuente_radio')
    st.session_state['metodo'] = st.radio('Método de análisis', ['Método 1 - Agua/Aire', 'Método 2 - Ciclo refrigerante'], key='metodo_radio')
    st.session_state['size'] = st.selectbox('Tamaño referencia', list(PRESETS.keys()), key='size_sel')
    p = PRESETS[st.session_state['size']]
    for k,v in p.items(): st.session_state.setdefault(k,v)
    if st.session_state['metodo'].endswith('Ciclo refrigerante'):
        st.session_state['ref'] = st.selectbox('Refrigerante', list(REF_TABLES.keys()), index=list(REF_TABLES.keys()).index(st.session_state.get('ref','R410A')), key='ref_sel')
    st.markdown('---')

source = st.session_state['fuente']
method = 'M1' if st.session_state['metodo'].startswith('Método 1') else 'M2'
vals = {}
if source == 'Loxone Miniserver':
    st.markdown('### Loxone Miniserver')
    vals = load_miniserver()
elif source == 'ThingsBoard API':
    st.markdown('### ThingsBoard API')
    tb_host = st.text_input('Host', value='https://thingsboard.cloud')
    tb_user = st.text_input('Usuario')
    tb_pass = st.text_input('Password', type='password')
    tb_dev  = st.text_input('Device ID')
    dias_h  = st.slider('Días histórico', 1, 90, 7)
    if st.button('Conectar ThingsBoard'):
        try:
            token = requests.post(tb_host+'/api/auth/login', json={'username':tb_user,'password':tb_pass}, timeout=10).json()['token']
            headers = {'X-Authorization': 'Bearer '+token}
            keys = ['T_in_evap','T_out_evap','T_in_cond','T_out_cond','flow_evap','flow_cond','power_kw','p_suction','T_suction','p_discharge','T_discharge','p_cond_out','T_cond_out']
            r = requests.get(tb_host+f'/api/plugins/telemetry/DEVICE/{tb_dev}/values/timeseries?keys='+','.join(keys), headers=headers, timeout=15)
            vals = {k: float(v[0]['value']) for k,v in r.json().items() if v}
            st.session_state['tb_vals']=vals
            st.success('Conectado')
        except Exception as e:
            st.error(str(e))
    vals = st.session_state.get('tb_vals', {})


tabs = st.tabs(['Diagnóstico', 'Histórico'])
with tabs[0]:
    st.markdown('### Entrada de datos')
    if method == 'M1':
        has_flow = st.checkbox('Tengo caudalímetros', value=st.session_state.get('has_flow', True), key='has_flow_chk')
        st.session_state['has_flow'] = has_flow
        c1,c2 = st.columns(2)
        with c1:
            tie = st.number_input('T entrada evap (C)', value=float(vals.get('T_in_evap', st.session_state['tie'])), step=0.1, key='tie_in')
            toe = st.number_input('T salida evap (C)', value=float(vals.get('T_out_evap', st.session_state['toe'])), step=0.1, key='toe_in')
            tic = st.number_input('T entrada cond (C)', value=float(vals.get('T_in_cond', st.session_state['tic'])), step=0.1, key='tic_in')
            toc = st.number_input('T salida cond (C)', value=float(vals.get('T_out_cond', st.session_state['toc'])), step=0.1, key='toc_in')
        with c2:
            if has_flow:
                qe = st.number_input('Caudal evap (m3/h)', min_value=0.0, value=float(vals.get('flow_evap', 18.0)), step=0.1, key='qe_in')
                qc = st.number_input('Caudal cond (m3/h)', min_value=0.0, value=float(vals.get('flow_cond', 20.0)), step=0.1, key='qc_in')
            pel = st.number_input('Potencia compresor (kW)', min_value=0.1, value=float(vals.get('power_kw', st.session_state['pel'])), step=0.5, key='pel_in')
            aux = st.number_input('Potencia auxiliares (kW)', min_value=0.0, value=float(st.session_state['aux']), step=0.5, key='aux_in')
            cop_cat = st.number_input('COP catálogo', min_value=0.1, value=3.5, step=0.1)
        if st.button('Analizar Método 1'):
            dt_e = tie-toe; dt_c = toc-tic; T_L=(tie+toe)/2; T_H=(tic+toc)/2; T_LK=T_L+273.15; T_HK=T_H+273.15
            COP_CR = T_LK/(T_HK-T_LK) if T_HK>T_LK else 999; COP_CHP = T_HK/(T_HK-T_LK) if T_HK>T_LK else 999
            ptot = pel + aux
            if has_flow:
                Q_frio = q_kw(qe, dt_e); Q_calor = q_kw(qc, dt_c); COP_R = Q_frio/ptot if ptot>0 else 0; COP_HP = Q_calor/ptot if ptot>0 else 0
            else:
                Q_frio = Q_calor = COP_R = COP_HP = 0
            diags, eta_R, dt_cycle = diag_agua(dt_e, dt_c, T_L, T_H, COP_R, COP_HP, COP_CR, COP_CHP, has_flow, Q_frio, Q_calor, ptot)
            cols = st.columns(4)
            cols[0].metric('COP chiller', f'{COP_R:.2f}')
            cols[1].metric('COP BC', f'{COP_HP:.2f}')
            cols[2].metric('η/Carnot', f'{eta_R:.1f}%')
            cols[3].metric('Q frío', f'{Q_frio:.1f} kW')
            render_diags(diags)
            save_record({'ts': datetime.now().isoformat(), 'method': 'M1', 'cop_real': round(COP_R,3), 'eff_pct': round(eta_R,1), 'eta_is': None, 'dt_evap': round(dt_e,2), 'dt_cond': round(dt_c,2)})
    else:
        c1,c2 = st.columns(2)
        with c1:
            p1 = st.number_input('p1 succión (bar)', min_value=0.1, value=float(vals.get('p_suction', st.session_state['p1'])), step=0.1, key='p1_in')
            T1 = st.number_input('T1 succión (C)', value=float(vals.get('T_suction', st.session_state['T1'])), step=0.1, key='T1_in')
            p2 = st.number_input('p2 descarga (bar)', min_value=0.1, value=float(vals.get('p_discharge', st.session_state['p2'])), step=0.1, key='p2_in')
            T2 = st.number_input('T2 descarga (C)', value=float(vals.get('T_discharge', st.session_state['T2'])), step=0.1, key='T2_in')
        with c2:
            p3 = st.number_input('p3 condensación (bar)', min_value=0.1, value=float(vals.get('p_cond_out', st.session_state['p3'])), step=0.1, key='p3_in')
            T3 = st.number_input('T3 salida cond (C)', value=float(vals.get('T_cond_out', st.session_state['T3'])), step=0.1, key='T3_in')
            pel2 = st.number_input('Potencia compresor (kW)', min_value=0.1, value=float(vals.get('power_kw', st.session_state['pel'])), step=0.5, key='pel2_in')
            eta_is = st.number_input('η isentrópica estimada', min_value=0.3, max_value=1.0, value=float(st.session_state['eta_is']), step=0.01, key='eta_is_in')
        if st.button('Analizar Método 2'):
            ref = st.session_state.get('ref', 'R410A')
            h1,h2r,h3,h2s,T_evap_sat,T_cond_sat,src = get_enthalpies(ref,p1,T1,p2,T2,p3,T3,eta_is)
            dh_ref = h2r-h3; dh_comp = h2r-h1; COP_R = dh_ref/dh_comp if dh_comp>0 else 0
            T_LK = T_evap_sat+273.15; T_HK = T_cond_sat+273.15; COP_Carnot = T_LK/(T_HK-T_LK) if T_HK>T_LK else 999
            eta_is_real = (h2s-h1)/(h2r-h1) if (h2r-h1)>0 else eta_is
            diags, SH, SC, PR, eta_rel = diag_ciclo(T_evap_sat,T_cond_sat,T1,T2,T3,p1,p2,h1,h2r,h3,h2s,eta_is_real,COP_R,COP_Carnot)
            cols = st.columns(5)
            cols[0].metric('COP ciclo', f'{COP_R:.2f}')
            cols[1].metric('COP Carnot', f'{COP_Carnot:.2f}')
            cols[2].metric('η/Carnot', f'{eta_rel:.1f}%')
            cols[3].metric('η isent. real', f'{eta_is_real*100:.1f}%')
            cols[4].metric('PR', f'{PR:.2f}')
            st.caption('Fuente entalpías: '+src)
            render_diags(diags)
            save_record({'ts': datetime.now().isoformat(), 'method': 'M2', 'cop_real': round(COP_R,3), 'eff_pct': round(eta_rel,1), 'eta_is': round(eta_is_real,3), 'SH': round(SH,2), 'SC': round(SC,2), 'PR': round(PR,2)})

with tabs[1]:
    render_history(method)
