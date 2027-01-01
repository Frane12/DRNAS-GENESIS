from range import *
b=read(9236992+512,15865018);assert hashlib.sha256(b).hexdigest()=='8225398d05330ff53a918e0645ecb0efda53e09723254d6a21748c1abcebeee9';Path('/tmp/ab2/raw/count/errors.json').write_bytes(b);print('verified errors',len(b))
