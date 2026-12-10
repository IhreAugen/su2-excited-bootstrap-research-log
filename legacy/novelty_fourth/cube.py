"""All fourth-order bare Kato paths with six distinct elementary faces."""
import itertools, json
from fractions import Fraction as F
from collections import Counter
def val():
    # Direction normals signed a,b,c. A cube edge is an unordered pair of adjacent faces.
    faces=(1,-1,2,-2,3,-3)
    def energy(prefix):
        front=set(prefix)
        n=sum(a!=-b and ((a in front)!=(b in front))
             for a,b in itertools.combinations(faces,2))
        return F(3*n,4)
    denoms=Counter()
    for seq in itertools.permutations(faces[1:]):
        order=(faces[0],)+seq
        denoms[tuple(3-energy(order[:j]) for j in (2,3,4))]+=1
    one_cube=sum(F(n,256)/(a*b*c) for (a,b,c),n in denoms.items())
    if sum(denoms.values())!=120 or not one_cube<0: raise ArithmeticError('bad shell')
    return dict(paths_per_incoming_face=240,counts_per_cube={','.join(map(str,key)):n for key,n in denoms.items()},
                weight_six_normalized_traces='1/1024',weight_two_unnormalized_endpoints='1/256',
                scalar_coefficient_two_cubes=str(2*one_cube))
if __name__=='__main__':print(json.dumps(val(),indent=2))
