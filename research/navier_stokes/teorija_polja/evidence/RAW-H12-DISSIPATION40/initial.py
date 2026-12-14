from dissipate import field,Q
for q,v in sorted(field.items()):
    print(*q,*(v[j]/Q for i in range(3) for j in (i,i+3)))
