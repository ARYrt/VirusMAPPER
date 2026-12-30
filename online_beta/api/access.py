"""Who is asking: checks the signed identity Cloudflare Access attaches.

The page's own address can be guessed around: the function behind it has a URL
of its own, reachable by anyone who learns it. So nothing here trusts that a
request came through Cloudflare. It trusts only the token Access signs, which
arrives in ``Cf-Access-Jwt-Assertion``, and only when that token is for this
application, is in date, and names somebody on the invite list.

Standard library only. Verifying an RSA signature needs no secret and no
special arithmetic: raise the signature to the public exponent and compare the
result, whole, with the one encoding PKCS#1 v1.5 allows. Comparing the whole
block, rather than parsing it, is what closes the known forgeries.
"""

import base64
import binascii
import hashlib
import hmac
import json
import time
import urllib.request

HEADER = "cf-access-jwt-assertion"
MAX_TOKEN = 8192
#: Seconds of disagreement tolerated between Cloudflare's clock and this one.
LEEWAY = 30
KEYS_FRESH = 3600
#: Access keeps a replaced key valid for days, so old keys outlive an outage.
KEYS_USABLE = 86400
#: An unknown key id causes a refetch, but no oftener than this. Otherwise
#: anybody could make the function call out on every request.
REFETCH_EVERY = 60
MIN_KEY_BITS = 2048

# DER prefix of DigestInfo for SHA-256 (RFC 8017, section 9.2, note 1).
_SHA256_PREFIX = bytes.fromhex("3031300d060960864801650304020105000420")


class Refused(Exception):
    """The caller is not admitted. ``reason`` is for the log, never the caller."""

    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


class Unavailable(Exception):
    """Cloudflare's public keys could not be fetched, so nobody can be checked."""


def _b64(text):
    try:
        raw = text.encode("ascii")
        return base64.b64decode(raw + b"=" * (-len(raw) % 4), altchars=b"-_", validate=True)
    except (UnicodeEncodeError, binascii.Error, ValueError) as error:
        raise Refused("malformed") from error


def _object(part):
    try:
        value = json.loads(_b64(part).decode("utf-8"))
    except (ValueError, RecursionError) as error:
        raise Refused("malformed") from error
    if not isinstance(value, dict):
        raise Refused("malformed")
    return value


def signature_is_valid(message, signature, modulus, exponent):
    size = (modulus.bit_length() + 7) // 8
    if modulus.bit_length() < MIN_KEY_BITS or len(signature) != size:
        return False
    number = int.from_bytes(signature, "big")
    if number >= modulus:
        return False
    tail = _SHA256_PREFIX + hashlib.sha256(message).digest()
    expected = b"\x00\x01" + b"\xff" * (size - len(tail) - 3) + b"\x00" + tail
    return hmac.compare_digest(pow(number, exponent, modulus).to_bytes(size, "big"), expected)


def _fetch(url):
    # Cloudflare turns away urllib's default User-Agent on some hosts.
    request = urllib.request.Request(url, headers={"User-Agent": "virusmapper-beta"})
    with urllib.request.urlopen(request, timeout=5) as answer:
        return json.loads(answer.read(262144).decode("utf-8"))


class Keys:
    """Access's current public keys, by key id."""

    def __init__(self, team_domain, fetch=_fetch, clock=time.time):
        self.url = "https://%s/cdn-cgi/access/certs" % team_domain
        self._fetch = fetch
        self._clock = clock
        self._keys = {}
        self._fetched = None
        self._tried = None

    def _refresh(self, now):
        if self._tried is not None and 0 <= now - self._tried < REFETCH_EVERY:
            return
        self._tried = now
        try:
            document = self._fetch(self.url)
            found = {}
            for key in document["keys"]:
                if key.get("kty") == "RSA" and key.get("alg", "RS256") == "RS256":
                    found[key["kid"]] = (int.from_bytes(_b64(key["n"]), "big"),
                                         int.from_bytes(_b64(key["e"]), "big"))
        except Exception:  # any failure here means the same: keep what we have
            return
        if found:
            self._keys, self._fetched = found, now

    def get(self, kid):
        now = self._clock()
        age = None if self._fetched is None else now - self._fetched
        if age is None or age > KEYS_FRESH or kid not in self._keys:
            self._refresh(now)
        if self._fetched is None or now - self._fetched > KEYS_USABLE:
            raise Unavailable("no usable signing keys")
        return self._keys.get(kid)


class Gate:
    """Admits the invited, by verified address."""

    def __init__(self, team_domain, audience, invited, fetch=_fetch, clock=time.time):
        self.issuer = "https://" + team_domain
        self.audience = audience
        self.invited = frozenset(a.strip().lower() for a in invited if a.strip())
        self.configured = bool(team_domain and audience)
        self._clock = clock
        self._keys = Keys(team_domain, fetch=fetch, clock=clock)

    def admit(self, token):
        """The caller's address, lower case. Raises :class:`Refused`."""

        if not self.configured:
            raise Refused("not_configured")
        if not token:
            raise Refused("no_token")
        if not isinstance(token, str) or len(token) > MAX_TOKEN or token.count(".") != 2:
            raise Refused("malformed")
        head, body, signature = token.split(".")
        header = _object(head)
        # Pinned, not read from the token: "none" and the HMAC trick end here.
        if header.get("alg") != "RS256" or "crit" in header:
            raise Refused("algorithm")
        kid = header.get("kid")
        if not isinstance(kid, str):
            raise Refused("malformed")
        key = self._keys.get(kid)
        if key is None:
            raise Refused("unknown_key")
        signed = (head + "." + body).encode("ascii")
        if not signature_is_valid(signed, _b64(signature), *key):
            raise Refused("signature")
        return self._check(_object(body))

    def _check(self, claims):
        now = self._clock()
        audience = claims.get("aud")
        if isinstance(audience, str):
            audience = [audience]
        if not isinstance(audience, list) or self.audience not in audience:
            raise Refused("audience")
        if claims.get("iss") != self.issuer:
            raise Refused("issuer")
        if claims.get("type", "app") != "app":
            raise Refused("token_type")
        for name in ("exp", "nbf"):
            if isinstance(claims.get(name), bool) or not isinstance(claims.get(name), (int, float)):
                raise Refused("malformed")
        if now > claims["exp"] + LEEWAY:
            raise Refused("expired")
        if now < claims["nbf"] - LEEWAY:
            raise Refused("not_yet_valid")
        email = claims.get("email")
        if not isinstance(email, str) or email.strip().lower() not in self.invited:
            raise Refused("not_invited")
        return email.strip().lower()
