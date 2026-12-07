// Same TCAG order and U/ambiguity handling as the scalar translator.
inline constexpr auto translated_codon_indices=[] {
    std::array<signed char,256> ids{};
    for(auto& id:ids)id=-1;
    ids['T']=0;ids['C']=1;ids['A']=2;ids['G']=3;
    return ids;
}();
inline constexpr char translated_standard_code[]="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
inline constexpr auto translated_amino_indices=[] {
    std::array<signed char,256> ids{};
    for(auto& id:ids)id=-1;
    constexpr char alphabet[]="ACDEFGHIKLMNPQRSTVWY";
    for(int i=0;i<20;++i)ids[static_cast<unsigned char>(alphabet[i])]=i;
    ids[0]=20; // Preserve strchr's match at the terminating null.
    return ids;
}();

static inline char aa_lookup(char a,char b,char c){
    const int x=translated_codon_indices[static_cast<unsigned char>(a)];
    const int y=translated_codon_indices[static_cast<unsigned char>(b)];
    const int z=translated_codon_indices[static_cast<unsigned char>(c)];
    if((x|y|z)<0)return 0;
    return translated_standard_code[16*x+4*y+z];
}

static inline int aa_id_lookup(char c){return translated_amino_indices[static_cast<unsigned char>(c)];}
