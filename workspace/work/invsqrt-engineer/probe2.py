import kickmix as km, numpy as np
for name in ['iadd','isub','init_lookup','del_lookup','hmr','init_and','del_and','z_pow','push_condition','unary_iteration','flip_if_less_than','reset','mark','neg','left_rotate']:
    print('=====',name); print(getattr(km.CircuitBuilder,name).__doc__)
