import sys, kickmix as km
c=km.Circuit.from_file(sys.argv[1],format=sys.argv[1].rsplit('.',1)[1]); c.to_file(sys.argv[2],format='kmx')
