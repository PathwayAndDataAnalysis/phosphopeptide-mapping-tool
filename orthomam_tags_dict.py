pairs_dic = {}

with open("./input/orthomam_num_protein_pairs.txt") as pairs:
    for line in pairs:
        i = line.index(' ')
        num = line[:i].strip()
        tag = line[i+1:].strip()
        pairs_dic[tag] = num

#for p in pairs_dic:
#    print(p, pairs_dic[p], end='')
#    input()