
CPUS=$1

cd /opt/interproscan && \
python3 setup.py -f interproscan.properties &> /output/setup.log && \
cd - && \
/opt/interproscan/interproscan.sh --input /input/peptides.fa \
    --disable-precalc --output-dir /output \
    --tempdir /temp --pathways  --goterms \
    --cpu $CPUS &> /output/run.log