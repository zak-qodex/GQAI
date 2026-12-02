import sys, kickmix as km
km.Circuit.from_file(sys.argv[1]).to_file(sys.argv[2], format='kmx')
