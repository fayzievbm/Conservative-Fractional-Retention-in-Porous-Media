"""Run a configured column simulation. Example: python run_simulation.py --config configs/pulse.json"""
import argparse,json
from pathlib import Path
from retention_model import Parameters,PulseSchedule
from solver import Solver,save_result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--config',default='configs/pulse.json')
    ap.add_argument('--output',default=None)
    args=ap.parse_args()
    cfg=json.loads(Path(args.config).read_text(encoding='utf-8'))
    p=Parameters(**cfg['parameters']);schedule=PulseSchedule(cfg['injection'])
    r=Solver(p).simulate(schedule,cfg['final_time'],cfg['dt'],save_every=0)
    out=args.output or cfg.get('output','results/simulation')
    save_result(r,out)
    Path(out,'configuration.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    print(json.dumps(r['diagnostics'],indent=2))
    print('Saved results to',Path(out).resolve())

if __name__=='__main__':main()
