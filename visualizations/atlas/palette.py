"""Colours. One colour, one status, in every figure."""
HEX = dict(
    page="#070a13", ink="#f3f0e6", muted="#a3a6b0", faint="#5a5f6e", hair="#262b3a",
    ivory="#f0ece0", gold="#c8921a", blue="#4a74c4", aqua="#10a88c", orange="#e8682a",
    violet="#8f7be8", grey="#7d8190",
)
RGB = {k: tuple(int(v[i:i + 2], 16) / 255 for i in (1, 3, 5)) for k, v in HEX.items()}
