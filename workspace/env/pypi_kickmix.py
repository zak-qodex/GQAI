import json, urllib.request
d = json.load(urllib.request.urlopen("https://pypi.org/pypi/kickmix/json"))
print("latest", d["info"]["version"], d["info"].get("project_urls"))
for v, fs in d["releases"].items():
    print(v, [(f["filename"], f["upload_time"]) for f in fs if "cp313" in f["filename"] and "linux" in f["filename"]])
