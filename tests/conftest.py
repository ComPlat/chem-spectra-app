import pytest
from matplotlib.figure import Figure

from chem_spectra import create_app


@pytest.fixture
def app():
    app = create_app({'TESTING': True})

    yield app


@pytest.fixture
def client(app):
    return app.test_client()


@pytest.fixture
def saved_figures(monkeypatch):
    """Every figure saved while the test runs, in order.

    Each image is drawn on a `Figure` of its own (lib/shared/figure.py), so
    what was drawn is read from that figure's axes -- limits, labels, lines,
    texts -- after the render, rather than by intercepting pyplot calls.
    """
    figures = []
    real_savefig = Figure.savefig

    def recording_savefig(self, *args, **kwargs):
        figures.append(self)
        return real_savefig(self, *args, **kwargs)

    monkeypatch.setattr(Figure, 'savefig', recording_savefig)
    return figures
