"""One physical solve per control. Small paired adversaries re-use Handover seeds."""
from physics import *
from evolve import write


def panel(folder):
    import nemesis
    phases=nemesis.generate(folder/'seeds')
    for index in (0,4,9):
        for label,n,dt,cfl in [('base',32,.01,1.1),('time',32,.005,.55),('space',48,.005,.55)]:
            name=f'phase{index}-{label}'
            raw=folder/name/'fields'
            run(raw,phases[index],n,dt=dt,cfl=cfl,threads=1,cloud=7)
            measure(raw,folder/name/'nodes')


if __name__=='__main__':
    panel(Path(sys.argv[1]))
