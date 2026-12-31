"""Optional public-parameter PyBaMM example, completely separate from custom LMB studies."""
import os
os.environ['PYBAMM_DISABLE_TELEMETRY']='true'
import numpy as np
def solve(p):
    import pybamm as pb
    if pb.__version__!='25.10.2':raise ValueError('DFN 扩展按 PyBaMM 25.10.2 验证，请使用独立环境。')
    params=pb.ParameterValues('OKane2022')
    T=p['temperature']+273.15
    params.update({'Ambient temperature [K]':T,'Initial temperature [K]':T})
    model=pb.lithium_ion.DFN({'thermal':'lumped','SEI':'solvent-diffusion limited','SEI porosity change':'true',
        'lithium plating':'partially reversible','lithium plating porosity change':'true'})
    s=p['seconds'];C=p['rate']
    if 2*s*C>3600:raise ValueError('该公开算例限制在浅循环，不能直接外推寿命。')
    cycle=(f'Discharge at {C}C for {s} seconds',f'Rest for {p["rest"]} seconds',f'Charge at {C}C for {s} seconds')
    sim=pb.Simulation(model,experiment=pb.Experiment([cycle]*p['cycles'],period='10 seconds'),
        parameter_values=params,solver=pb.IDAKLUSolver(rtol=1e-6,atol=1e-8))
    sol=sim.solve()
    def a(name):return np.asarray(sol[name].entries).ravel()
    t=a('Time [s]');voltage=a('Voltage [V]'); temp=a('X-averaged cell temperature [K]')-273.15
    dead=a('X-averaged negative dead lithium concentration [mol.m-3]')
    sei=a('Loss of capacity to negative SEI [A.h]')*1000
    metal=a('Loss of capacity to negative lithium plating [A.h]')*1000
    salt=a('X-averaged electrolyte concentration [mol.m-3]')
    return dict(series={'时间 (s)':t,'端电压 (V)':voltage,'电流 (A)':a('Current [A]'),'电芯温度 (°C)':temp,
            '平均盐浓度 (mol/m³)':salt,'SEI 容量损失 (mAh)':sei,'镀锂相关容量 (mAh)':metal,'负极平均死锂 (mol/m³)':dead},
       metrics={'终点电压 (V)':voltage[-1],'终点 SEI 容量损失 (mAh)':sei[-1],'峰值温度 (°C)':temp.max(),'终点死锂 (mol/m³)':dead[-1]},
       checks={'完成规定时间':bool(abs(t[-1]-(2*s+p['rest'])*p['cycles'])<1e-4),'平均浓度正值':bool(salt.min()>0),
           'SEI 净增长':bool(sei[-1]>=sei[0]-1e-8),'死锂非负（含容差）':bool(dead.min()>=-1e-6)},
       limits=['固定 PyBaMM 25.10.2 的 OKane2022 锂离子参数集，含 SEI、部分可逆镀锂及孔隙演化。','宿主负极镀锂与锂金属负极有别。只能复现公开参数浅循环，未校准长期寿命或实际材料。'])
MODELS={'dfn':dict(title='DFN 电热与副反应',scope='可选 PyBaMM 扩展 · OKane2022 锂离子电池浅循环。',solve=solve,params={
'temperature':['电芯初温与环境温度','°C',25.,0,45],'rate':['充放电倍率','C',.5,.1,1.],
'seconds':['单向时长','s',360,60,1800],'rest':['放电后静置','s',60,10,3600],'cycles':['循环数','次',1,1,20]})}

