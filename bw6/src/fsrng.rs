use crate::transcript::{Reader, Transcript};

/// A deterministic rng bound to the transcript, for the randomness of batched opening
/// verification.
///
/// The verifier has no secret and needs none: the randomness only has to be unpredictable to the
/// prover when it fixes the proof, which binding it to the transcript already ensures.
pub fn fiat_shamir_rng(transcript: &mut Transcript) -> Reader {
    transcript.challenge(b"fiat_shamir_rng")
}
