import ast
from types import CodeType

def definition(path, name):
    text = path.read_text()
    node = next(x for x in ast.parse(text).body if isinstance(x, ast.FunctionDef) and x.name == name)
    return ast.get_source_segment(text, node)

def code_of(source, filename):
    namespace = {}
    exec(compile(source, filename, "exec", dont_inherit=True), namespace)
    return namespace["external_node_chain"].__code__

def signature(code):
    return (code.co_code, code.co_names, code.co_varnames, code.co_freevars,
            code.co_argcount, code.co_kwonlyargcount,
            tuple(signature(x) if isinstance(x, CodeType) else x for x in code.co_consts))


def describe(fn):
    return dict(file=fn.__code__.co_filename, line=fn.__code__.co_firstlineno,
                name=fn.__name__, globals_name=fn.__globals__.get("__name__"))
