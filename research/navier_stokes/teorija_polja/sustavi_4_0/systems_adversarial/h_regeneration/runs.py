from more import trials,run,Path,sys
jobs=[(0,48,1),(0,48,2),(0,64,1),(2,48,1),(2,48,2),(2,64,1)]
if __name__=='__main__':
    for i in map(int,sys.argv[2:]):
        c,n,d=jobs[i]
        # All are complete trajectories from 0. No restarting from MAC output.
        run(Path(sys.argv[1]),trials[c],n,d)
