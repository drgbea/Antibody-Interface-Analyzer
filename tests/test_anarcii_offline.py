"""Integration check that AbNumber/ANARCII numbering works without network access."""

import socket

from abnumber import Chain


def test_anarcii_numbering_does_not_require_network(monkeypatch):
    def deny_network(*args, **kwargs):
        raise AssertionError("ANARCII attempted an outbound network connection")

    monkeypatch.setattr(socket.socket, "connect", deny_network)
    monkeypatch.setattr(socket.socket, "connect_ex", deny_network)
    monkeypatch.setattr(socket, "create_connection", deny_network)

    # Trastuzumab heavy-chain variable domain; inference should use packaged weights.
    sequence = (
        "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFT"
        "ISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS"
    )
    numbered = Chain(sequence, scheme="imgt", use_anarcii=True)

    assert len(numbered) > 0
    assert numbered.scheme == "imgt"
