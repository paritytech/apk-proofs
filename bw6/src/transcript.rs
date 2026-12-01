use ark_ec::CurveGroup;
use ark_ff::PrimeField;
use ark_serialize::CanonicalSerialize;
use ark_transcript::{CounterXofHasher, Keccak256, digest::ExtendableOutput};
use w3f_pcs::pcs::{Commitment, RawVerifierKey};

use crate::domain::FftDomain;
use crate::piop::{RegisterCommitments, RegisterEvaluations};
use crate::{KeysetCommitment, PublicInput};

/// The XoF primitive apk-proofs commits to: Keccak-256 in counter mode.
///
/// EVM-friendly — `keccak256` is a Solidity precompile, so a Solidity
/// verifier can reproduce the transcript's output stream efficiently.
pub type ApkXof = CounterXofHasher<Keccak256>;

/// Fiat-Shamir transcript concrete type used throughout apk-proofs.
pub type Transcript = ark_transcript::Transcript<ApkXof>;

/// Challenge / witness reader concrete type.
pub type Reader = ark_transcript::Reader<<ApkXof as ExtendableOutput>::Reader>;

pub(crate) trait ApkTranscript<F: PrimeField> {
    fn set_protocol_params<D: FftDomain<F>, VK: RawVerifierKey>(
        &mut self,
        domain: &D,
        verifier_key: &VK,
    ) {
        // Bind the domain by size and generator rather than by serialising a concrete domain
        // type. Sizes are not powers of two on BW6-767, and prover and verifier disagreeing
        // about which domain a proof is over must be a verification failure, not silent.
        self._append_serializable(b"domain_size", &(domain.size() as u64));
        self._append_serializable(b"domain_generator", &domain.generator());
        self._append_serializable(b"vk", verifier_key);
    }

    fn set_keyset_commitment<C>(&mut self, keyset_commitment: &KeysetCommitment<F, C>)
    where
        C: Commitment<F>,
    {
        self._append_serializable(b"keyset_commitment", keyset_commitment);
    }

    fn append_public_input<IC: CurveGroup>(&mut self, public_input: &impl PublicInput<IC>) {
        self._append_serializable(b"public_input", public_input);
    }

    fn append_register_commitments<G: ark_ec::AffineRepr>(
        &mut self,
        register_commitments: &impl RegisterCommitments<G>,
    ) {
        self._append_serializable(b"register_commitments", register_commitments);
    }

    fn get_bitmask_aggregation_challenge(&mut self) -> F {
        self._get_128_bit_challenge(b"bitmask_aggregation")
    }

    fn append_2nd_round_register_commitments<G: ark_ec::AffineRepr>(
        &mut self,
        register_commitments: &impl RegisterCommitments<G>,
    ) {
        self._append_serializable(b"2nd_round_register_commitments", register_commitments);
    }

    fn get_constraints_aggregation_challenge(&mut self) -> F {
        self._get_128_bit_challenge(b"constraints_aggregation")
    }

    fn append_quotient_commitment<C: Commitment<F>>(&mut self, commitment: &C) {
        self._append_serializable(b"quotient", commitment);
    }

    fn get_evaluation_point(&mut self) -> F {
        self._get_128_bit_challenge(b"evaluation_point")
    }

    fn append_evaluations(
        &mut self,
        evals: &impl RegisterEvaluations<F>,
        q_at_zeta: &F,
        r_at_zeta_omega: &F,
    ) {
        self._append_serializable(b"register_evaluations", evals);
        self._append_serializable(b"quotient_evaluation", q_at_zeta);
        self._append_serializable(b"shifted_linearization_evaluation", r_at_zeta_omega);
    }

    fn get_opening_aggregation_challenges(&mut self, n: usize) -> Vec<F> {
        self._get_128_bit_challenges(b"opening_aggregation", n)
    }

    fn append_opening_proofs<P: CanonicalSerialize>(&mut self, at_zeta: &P, at_zeta_omega: &P) {
        self._append_serializable(b"opening_proof_at_zeta", at_zeta);
        self._append_serializable(b"opening_proof_at_zeta_omega", at_zeta_omega);
    }

    fn _get_128_bit_challenge(&mut self, label: &'static [u8]) -> F;

    fn _get_128_bit_challenges(&mut self, label: &'static [u8], n: usize) -> Vec<F>;

    fn _append_serializable(&mut self, label: &'static [u8], message: &impl CanonicalSerialize);
}

impl<F: PrimeField> ApkTranscript<F> for Transcript {
    fn _get_128_bit_challenge(&mut self, label: &'static [u8]) -> F {
        F::from(self.challenge(label).read_u128())
    }

    fn _get_128_bit_challenges(&mut self, label: &'static [u8], n: usize) -> Vec<F> {
        (0..n)
            .map(|_| <Self as ApkTranscript<F>>::_get_128_bit_challenge(self, label))
            .collect() //TODO: unlikely secure
    }

    fn _append_serializable(&mut self, label: &'static [u8], message: &impl CanonicalSerialize) {
        self.label(label);
        self.append(message);
    }
}
