// Forwards the beta's private address to the function behind it.
//
// It decides nothing. Cloudflare Access has already asked for the person's
// e-mail before this runs, and the function checks Access's signature again.
// This exists because the function's own address answers only to its own name,
// so Cloudflare cannot point at it with a DNS record alone.
//
// Set one plain-text variable, ORIGIN: https://<id>.lambda-url.<region>.on.aws

const IDENTITY_HEADER = "cf-access-jwt-assertion";
// The only request headers that travel. Everything else, including any other
// header claiming an identity and the Access cookies, stays here.
const FORWARDED = [IDENTITY_HEADER, "content-type", "accept", "x-virusmapper"];

function refuse(status, code, message) {
  return new Response(JSON.stringify({ error: { code, message } }), {
    status,
    headers: { "Content-Type": "application/json", "Cache-Control": "no-store" },
  });
}

export default {
  async fetch(request, env) {
    if (!request.headers.get(IDENTITY_HEADER)) {
      return refuse(403, "sign_in", "Sign in again: open the page's usual address.");
    }
    if (!/^https:\/\/[a-z0-9]+\.lambda-url\.[a-z0-9-]+\.on\.aws\/?$/.test(env.ORIGIN || "")) {
      return refuse(503, "not_configured", "The beta is not connected yet.");
    }

    const from = new URL(request.url);
    const headers = new Headers();
    for (const name of FORWARDED) {
      const value = request.headers.get(name);
      if (value) headers.set(name, value);
    }
    const hasBody = request.method !== "GET" && request.method !== "HEAD";
    let answer;
    try {
      answer = await fetch(env.ORIGIN.replace(/\/$/, "") + from.pathname + from.search, {
        method: request.method,
        headers,
        body: hasBody ? await request.arrayBuffer() : undefined,
        redirect: "manual",
      });
    } catch {
      return refuse(502, "unreachable", "The beta did not answer. Try again in a minute.");
    }
    // Lambda answers 429 or 403 itself, with no page, when it is switched off.
    const own = answer.headers.has("content-security-policy");
    if (!own && answer.status >= 400) {
      return refuse(503, "paused", "The beta is paused. Ask Ary when it will be back.");
    }
    return answer;
  },
};
