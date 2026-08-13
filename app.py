import io
import streamlit as st
import pandas as pd
from Bio import SeqIO
from Bio import Align
from utils import (validate_sequence,calculate_similarity,find_mutations,calculate_gc_content,align_sequences)

st.set_page_config(page_title="Genome Sequence Comparison Tool")

st.title("🧬 Genome Sequence Comparison Tool")

st.write("Compare biological sequences")

sequence_type = st.selectbox("Select Sequence Type",["DNA", "RNA", "Protein"])
input_method = st.radio("Choose Input Method",["Upload FASTA", "Enter Sequence Manually"])

if input_method == "Upload FASTA":

    uploaded_file1 = st.file_uploader("Upload Sequence 1 (FASTA)",type=["fasta", "fa"])

    uploaded_file2 = st.file_uploader("Upload Sequence 2 (FASTA)",type=["fasta", "fa"])

    if uploaded_file1 is not None and uploaded_file2 is not None:

        record1 = SeqIO.read(io.TextIOWrapper(uploaded_file1, encoding="utf-8"),"fasta")

        record2 = SeqIO.read(io.TextIOWrapper(uploaded_file2, encoding="utf-8"),"fasta")

        sequence1 = str(record1.seq).upper().strip()
        sequence2 = str(record2.seq).upper().strip()

        st.write("Sequence 1")
        st.write(sequence1)

        st.write("Sequence 2")
        st.write(sequence2)

        st.success("✅ Both FASTA files uploaded successfully!")

elif input_method == "Enter Sequence Manually":

    sequence1 = st.text_area("Enter Sequence 1",placeholder="Paste your sequence here")

    sequence2 = st.text_area("Enter Sequence 2",placeholder="Paste your sequence here")    


if st.button("Compare"):
        if not sequence1 or not sequence2:
            st.error("❌ Please enter or upload both sequences.")
            st.stop()

        if validate_sequence(sequence1, sequence_type) and validate_sequence(sequence2, sequence_type):

            st.success("✅ Both sequences are valid DNA sequences!")
            gc1 = None
            gc2 = None

            if sequence_type != "Protein":
                gc1 = calculate_gc_content(sequence1)
                gc2 = calculate_gc_content(sequence2)

            st.header("🧬 Sequence Statistics")

            col1, col2 = st.columns(2)

            with col1:
                st.subheader("🧬 Sequence 1")
    
                if sequence_type == "Protein":
                    st.metric("Length", f"{len(sequence1)} amino acids")
                else:
                    st.metric("Length", f"{len(sequence1)} bases")
                    st.metric("GC Content", f"{gc1:.2f}%")

            with col2:
                st.subheader("🧬 Sequence 2")
    
                if sequence_type == "Protein":
                    st.metric("Length", f"{len(sequence2)} amino acids")
                else:
                    st.metric("Length", f"{len(sequence2)} bases")
                    st.metric("GC Content", f"{gc2:.2f}%")
            
            
            alignment = align_sequences(sequence1, sequence2)
            with st.expander("🧬 View Pairwise Alignment"):

                st.write(alignment)
        
            st.header("📊 Comparison Results")

            similarity = calculate_similarity(sequence1, sequence2)
            mutations = find_mutations(sequence1, sequence2)
            col1, col2, col3 = st.columns(3)

            with col1:
                st.metric("Similarity", f"{similarity:.2f}%")

            with col2:
                st.metric("Mutations", len(mutations))

            with col3:
                st.metric("Alignment Score", f"{alignment.score:.1f}")
            
            st.subheader("🧬 Detected Mutations")

            mutation_data = []

            for m in mutations:
                mutation_data.append({"Position": m[0],"Original": m[1],"Mutated": m[2]})

            if mutation_data:
                df = pd.DataFrame(mutation_data)
                st.dataframe(df, use_container_width=True)
            else:
                st.success("✅ No mutations detected!")
            
            if sequence_type == "Protein":
                report = f"""
                Genome Sequence Comparison Report
                =================================

                Sequence Type: Protein

                Sequence 1
                -----------
                Length: {len(sequence1)} amino acids

                Sequence 2
                -----------
                Length: {len(sequence2)} amino acids

                Comparison Results
                ------------------
                Similarity: {similarity:.2f}%
                Alignment Score: {alignment.score}
                Number of Differences: {len(mutations)}

                Detected Differences
                --------------------
                """
            else:
                report = f"""
                Genome Sequence Comparison Report
                =================================

                Sequence Type: {sequence_type}

                Sequence 1
                -----------
                Length: {len(sequence1)} bases
                GC Content: {gc1:.2f}%

                Sequence 2
                -----------
                Length: {len(sequence2)} bases
                GC Content: {gc2:.2f}%

                Comparison Results
                ------------------
                Similarity: {similarity:.2f}%
                Alignment Score: {alignment.score}
                Number of Differences: {len(mutations)}

                Detected Mutations
                --------------------
                """
            if len(mutations) == 0:

                report += "No mutations detected.\n"

            else:

                for mutation in mutations:

                    report += (f"Position {mutation[0]} : "f"{mutation[1]} → {mutation[2]}\n")
            

            report += "\nPairwise Alignment\n"
            report += "=================================\n\n"
            report += str(alignment)
            report += "\n"
                

            st.download_button(label="📥 Download Report",data=report,file_name="Genome_Comparison_Report.txt",mime="text/plain")

        else:

            st.error("❌ Invalid sequence detected!")
