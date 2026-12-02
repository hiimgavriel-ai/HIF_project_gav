import sys,gzip
ks=set(open("kmers.txt").read().split()); K=31; n=0; hit=0; out=open(sys.argv[2],"a"); tag=sys.argv[1]
f=sys.stdin.buffer
while True:
    h=f.readline()
    if not h: break
    s=f.readline().strip().decode(); f.readline(); f.readline(); n+=1
    for i in range(0,len(s)-K+1,4):
        if s[i:i+K] in ks:
            out.write(f">{tag}_{n}\n{s}\n"); hit+=1; break
print(tag,n,hit,flush=True)
