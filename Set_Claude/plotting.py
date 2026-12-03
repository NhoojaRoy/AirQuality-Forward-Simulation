import logging
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import font_manager

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
_here = Path(__file__).parent
for font in (_here / "fonts").glob("*.otf"):
    font_manager.fontManager.addfont(font)
plt.style.use(_here / "airquality.mplstyle")
