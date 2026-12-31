from cases import *
# Amplified vertical component and full 3D perturbations.
trials=[
 ('mix',.04,1.4,0.,.000025,10.,.02,2),
 ('turn',.1,1.5,.4,.0002,8.,.02,2),
 ('jet',.5,1.5,0.,.00003,13.,.02,2),
 ('wild',.28,1.3,1.57,.00004,14.,.02,2)]
if __name__=='__main__':
    for i in map(int,sys.argv[2:]):
        run(Path(sys.argv[1]),trials[i],32)
