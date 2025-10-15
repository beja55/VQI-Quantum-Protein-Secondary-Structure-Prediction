# Quantum-Inspired Protein Structure Prediction

## Overview
This project investigates whether **quantum-inspired machine learning (QML)** models can predict **protein secondary structure** as accurately—or better—than classical models, while using **significantly fewer computational resources**.

We are not rebuilding AlphaFold. Instead, AlphaFold serves as a benchmark and feature source while we explore whether compact and interpretable quantum models can complement or compete with it—particularly in disordered or dynamic regions where AlphaFold predictions are less confident.

---

## Scientific Motivation
Proteins are chains of amino acids that fold into complex 3D shapes. Their **secondary structures**—α-helices, β-sheets, and coils—determine how they function biologically and play central roles in many diseases.

To ground the project, we focus on three medically significant **anchor proteins**:

| Protein | Dominant Structure | Disease Association |
|----------|--------------------|---------------------|
| **BRCA1 BRCT domain** | α-helix rich | Breast & ovarian cancer |
| **Amyloid-β fibrils** | β-sheet rich | Alzheimer’s disease |
| **α-Synuclein monomer** | Disordered | Parkinson’s disease |

These anchors provide clear, interpretable case studies before expanding to a larger protein panel.

---

## Project Structure

### Data Stages
1. **Anchor Dataset:** BRCA1, Amyloid-β, and α-Synuclein.  
2. **Expanded Dataset:** 20–30 proteins covering diverse structural types.

Each protein entry will include:
- Amino acid sequence  
- Experimental structure (PDB/DSSP)  
- Secondary structure labels  
- AlphaFold predictions and confidence scores  
- Reduced feature vectors (4–8 dimensions) suitable for quantum encoding  

---

### Modeling Pipeline

**Classical Models**
- Logistic Regression  
- Support Vector Machine (SVM)  
- Random Forest  
- Shallow Neural Network  

**Quantum-Inspired Models**
- Quantum Kernel SVM  
- Variational Quantum Circuits (4–8 qubits)  

**Evaluation Metrics**
- Accuracy  
- F1-score  
- Learning curves  
- Subregion performance (especially disordered regions)

---

## AlphaFold Integration
AlphaFold is central to the benchmarking process. It is used in three ways:
1. **Baseline comparison** against classical and quantum models.  
2. **Feature extraction**, including confidence scores and geometric descriptors.  
3. **Data completion**, used to fill missing structural information for training only (test data remain strictly experimental).  

This design ensures that quantum models are benchmarked against realistic and biologically grounded data.

---

## Roles and Contributions

### Computer Science Students
- Process sequences and structural data  
- Build, train, and evaluate machine learning models  
- Develop quantum and quantum-inspired pipelines  
- Ensure full documentation and reproducibility  

**Tools:**  
`Python`, `NumPy`, `pandas`, `scikit-learn`, `Qiskit`, `PennyLane`

---
