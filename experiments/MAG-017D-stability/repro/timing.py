"""Single fixed test rig. Millimetres and milliseconds except named SI quantities."""
import hashlib,json
PERIOD_MS, DT_MS, SAMPLE_MS = 150,1,1
RPM=400
PRE,DRIVEN=2,6
if DT_MS!=1 or SAMPLE_MS!=DT_MS or PERIOD_MS*RPM!=60000 or PERIOD_MS%SAMPLE_MS or SAMPLE_MS%DT_MS:
    raise ValueError("motor, sampling and step not synchronized")
FRAMES_PER_CYCLE=PERIOD_MS//SAMPLE_MS
START=PRE*FRAMES_PER_CYCLE
LATE=(PRE+2)*FRAMES_PER_CYCLE
LAST=(PRE+DRIVEN)*FRAMES_PER_CYCLE
NFRAMES=LAST+1
NSTEPS=(PRE+DRIVEN)*PERIOD_MS//DT_MS
T=PERIOD_MS/1000
END_S=(PRE+DRIVEN)*PERIOD_MS/1000
R=.025
BR=1.22
QX,QY,QZ=50.,-95.,0.
PHASE=90.
def spec():
    return dict(h=-QY,x=QX,z=QZ,phase=PHASE,direction='matched',profile='parked')
def require_fixed(cfg):
    if cfg!=spec():
        raise ValueError("Fixture cannot be tuned to a candidate")
def environment():
    return dict(source=spec(),source_radius_mm=R*1000,Br_T=BR,box_mm=[100,18,24],
                ground_y_mm=0,mu=.52,gravity_ramp_ms=60,mesh_y_offset_mm=1.2,
                registration='mold_datum_no_recentering',rpm=RPM,period_ms=PERIOD_MS,
                sense='CW_viewed_from_positive_Z',dt_ms=DT_MS,sample_ms=SAMPLE_MS,
                static_cycles=PRE,drive_cycles=DRIVEN,score_frames=[START,LAST],
                solver='mixed_Q1_BDF2',rtol=1e-6,atol=1e-9)
def rig_id():
    return hashlib.sha256(json.dumps(environment(),sort_keys=True).encode('ascii')).hexdigest()
